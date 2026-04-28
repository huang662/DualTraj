ip <- installed.packages()[,c('Package','Version')]
print(ip[ip[,'Package'] %in% c('monocle','Biobase','VGAM','Matrix'), , drop=FALSE])
