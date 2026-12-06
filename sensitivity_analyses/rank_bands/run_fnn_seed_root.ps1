# Trains one LFT seed root of 15_lft_seed_roots.R (conventional and ratio_augmented, both sites)
# with the locked trainer.
param([string]$RootName)
$ErrorActionPreference = "Continue"
$env:PYTHONPATH = "<analysis root>\python_lib"
$py = "<python environment>\Scripts\python.exe"
$trainer = "<analysis root>\scripts\05_train_fnn.py"
$rootPath = Join-Path "<rank-band folder>\roots" $RootName
$t0 = Get-Date
& $py $trainer --analysis-root $rootPath --sites Samsung Ilsan --panels LFT `
  --configurations conventional ratio_augmented --overwrite 2>&1 | Select-Object -Last 2
Write-Output ("ROOT {0} exit={1} {2}s" -f $RootName, $LASTEXITCODE, [int]((Get-Date) - $t0).TotalSeconds)
