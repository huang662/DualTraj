from __future__ import annotations

from pathlib import Path
import sys

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import dualtraj as dt
from dualtraj.realdata.response import BCC_BEST_RESPONSE


def main() -> None:
    out_dir = PROJECT_ROOT / "data" / "response_annotations"
    out_dir.mkdir(parents=True, exist_ok=True)

    bcc = pd.DataFrame(
        [{"patient_id": k, "best_response": v, "source": "PMC8023241"} for k, v in BCC_BEST_RESPONSE.items()]
    )
    bcc.to_csv(out_dir / "GSE123813_BCC_response.csv", index=False)

    gse179994 = dt.realdata.load_gse179994_response_table(
        str(PROJECT_ROOT / "external_sources" / "GSE179994_NatCancer_SuppTables.xlsx")
    )
    gse179994.to_csv(out_dir / "GSE179994_response_samples.csv", index=False)
    print(f"saved {out_dir}")


if __name__ == "__main__":
    main()
