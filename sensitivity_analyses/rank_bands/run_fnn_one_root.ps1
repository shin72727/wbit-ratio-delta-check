# Trains one band or set root (ratio_augmented, both sites) with the locked trainer: the 5-ratio
# band roots (Supplemental Figure 1), the 7-ratio band roots LFT7_* (Supplemental Figure 1 legend)
# and the ICC-matched set roots LFTM_* (Supplemental Table 9).
param([string]$RootName, [string]$Panel = "LFT")
$ErrorActionPreference = "Continue"
$env:PYTHONPATH = "<analysis root>\python_lib"
$py = "<python environment>\Scripts\python.exe"
$trainer = "<analysis root>\scripts\05_train_fnn.py"
$rootPath = Join-Path "<rank-band folder>\roots" $RootName
$t0 = Get-Date
& $py $trainer --analysis-root $rootPath --sites Samsung Ilsan --panels $Panel `
  --configurations ratio_augmented --overwrite 2>&1 | Select-Object -Last 3
Write-Output ("ROOT {0} exit={1} {2}s" -f $RootName, $LASTEXITCODE, [int]((Get-Date) - $t0).TotalSeconds)
