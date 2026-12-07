# WL65 2026-12-08: stage the S02 tree beside the 10 staged trees of checkpoint 1 (copies; the D: folders are not changed).
# -Src = folder holding NLR_S02_17taxa_T1.{treefile,contree,iqtree}. Writes work\b4_trees_11 and work\model_reports_11 on E: and an md5 list.
param([string]$Src = 'E:\_WL_NLR_HOGweave_EDF_2026-12-07\trees\NLR_S02_17taxa_T1')
$ErrorActionPreference = 'Stop'
$L = 'D:\_WL_NLR_HOGweave_EDF_2026-12-07'; $E = 'E:\_WL_NLR_HOGweave_EDF_2026-12-07'
$T = "$E\work\b4_trees_11"; $M = "$E\work\model_reports_11"
New-Item -ItemType Directory -Force $T, $M | Out-Null
Copy-Item "$L\work\b4_trees\*" $T; Copy-Item "$L\work\model_reports\*" $M
foreach ($x in 'treefile', 'contree') { Copy-Item "$Src\NLR_S02_17taxa_T1.$x" $T }
Copy-Item "$Src\NLR_S02_17taxa_T1.iqtree" $M
$rows = foreach ($f in (Get-ChildItem $T, $M -File)) { "{0}`t{1}`t{2}" -f $f.Directory.Name, $f.Name, (Get-FileHash $f.FullName -Algorithm MD5).Hash.ToLower() }
$rows | Set-Content -Encoding utf8 "$E\work\STAGED_11_trees_md5.tsv"
"trees: " + (Get-ChildItem $T -Filter *.treefile).Count + "  contree: " + (Get-ChildItem $T -Filter *.contree).Count + "  reports: " + (Get-ChildItem $M).Count
