from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
from pathlib import Path

import requests
import synapseclient


def get_authenticated_synapse(auth_token: str) -> synapseclient.Synapse:
    syn = synapseclient.Synapse(debug=False)
    syn.login(authToken=auth_token, silent=True)
    return syn


def get_download_info(syn: synapseclient.Synapse, syn_id: str, file_handle_id: str) -> dict:
    result = syn._getFileHandleDownload(file_handle_id, syn_id, "FileEntity")
    file_handle = result["fileHandle"]
    return {
        "synapse_id": syn_id,
        "file_handle_id": file_handle_id,
        "file_name": file_handle["fileName"],
        "content_size": int(file_handle["contentSize"]),
        "md5": file_handle.get("contentMd5"),
        "url": result["preSignedURL"],
    }


def md5_for_file(path: Path, chunk_size: int = 1024 * 1024 * 8) -> str:
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download_with_resume(info: dict, destination_dir: Path, syn: synapseclient.Synapse) -> Path:
    final_path = destination_dir / info["file_name"]
    part_path = final_path.with_suffix(final_path.suffix + ".part")
    meta_path = final_path.with_suffix(final_path.suffix + ".download.json")
    destination_dir.mkdir(parents=True, exist_ok=True)

    with open(meta_path, "w", encoding="utf-8") as handle:
        json.dump({k: v for k, v in info.items() if k != "url"}, handle, indent=2)

    expected_size = info["content_size"]
    expected_md5 = info.get("md5")
    current_url = info["url"]

    while True:
        current_size = part_path.stat().st_size if part_path.exists() else 0
        if current_size >= expected_size:
            break

        headers = {}
        mode = "wb"
        if current_size > 0:
            headers["Range"] = f"bytes={current_size}-"
            mode = "ab"

        try:
            with requests.get(current_url, headers=headers, stream=True, timeout=(30, 300)) as response:
                if response.status_code in (401, 403):
                    refreshed = get_download_info(syn, info["synapse_id"], info["file_handle_id"])
                    current_url = refreshed["url"]
                    continue
                response.raise_for_status()
                with open(part_path, mode) as handle:
                    for chunk in response.iter_content(chunk_size=1024 * 1024 * 8):
                        if chunk:
                            handle.write(chunk)
        except requests.RequestException:
            refreshed = get_download_info(syn, info["synapse_id"], info["file_handle_id"])
            current_url = refreshed["url"]
            time.sleep(5)
            continue

    if expected_md5:
        actual_md5 = md5_for_file(part_path)
        if actual_md5 != expected_md5:
            raise RuntimeError(f"MD5 mismatch for {part_path.name}: {actual_md5} != {expected_md5}")

    if final_path.exists():
        final_path.unlink()
    part_path.rename(final_path)
    return final_path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--syn-id", required=True)
    parser.add_argument("--file-handle-id", required=True)
    parser.add_argument("--destination-dir", required=True)
    args = parser.parse_args()

    auth_token = os.environ.get("SYNAPSE_AUTH_TOKEN")
    if not auth_token:
        raise RuntimeError("SYNAPSE_AUTH_TOKEN is required")

    syn = get_authenticated_synapse(auth_token)
    info = get_download_info(syn, args.syn_id, args.file_handle_id)
    destination = download_with_resume(info, Path(args.destination_dir), syn)
    print(destination)
    print(destination.stat().st_size)


if __name__ == "__main__":
    main()
