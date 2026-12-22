# Setup of the 10-ratio band roots (Figure 3, Supplemental Table 8): copies the locked paired
# parquets into the baseline root VALIDATE_top10 and runs first trainings with the locked trainer.
# All networks trained here were retrained by run_fnn_bands_retrain.ps1, whose predictions are the
# reported ones.
$ErrorActionPreference = "Continue"
$env:PYTHONPATH = "<analysis root>\python_lib"
$py = "<python environment>\Scripts\python.exe"
$trainer = "<analysis root>\scripts\05_train_fnn.py"
$L = "<analysis root>"
$B = "<rank-band folder>\roots"

# baseline root: copies of the locked parquets
$LC = "$B\VALIDATE_top10"
foreach ($tag in @("Samsung_CBC", "Ilsan_CBC", "Ilsan_LFT")) {
  if (-not (Test-Path "$LC\derived\modeling\$($tag)_paired.parquet")) {
    Copy-Item "$L\derived\modeling\$($tag)_paired.parquet" "$LC\derived\modeling\"
  }
}

function Train($root, $site, $panel, $configs) {
  $t0 = Get-Date
  & $py $trainer --analysis-root $root --sites $site --panels $panel --configurations @($configs) 2>&1 |
    Select-Object -Last 1
  $dt = [int]((Get-Date) - $t0).TotalSeconds
  Write-Output ("DONE {0} {1} {2} [{3}] exit={4} {5}s" -f (Split-Path $root -Leaf), $site, $panel, ($configs -join "+"), $LASTEXITCODE, $dt)
}

# baseline (conventional + top-10). The Samsung LFT ratio_augmented network is trained only by
# run_fnn_bands_retrain.ps1, which retrains all baseline networks.
Train $LC "Samsung" "LFT" @("conventional")
Train $LC "Ilsan"   "LFT" @("conventional", "ratio_augmented")
Train $LC "Samsung" "CBC" @("conventional", "ratio_augmented")
Train $LC "Ilsan"   "CBC" @("conventional", "ratio_augmented")

# bands (ratio_augmented only)
foreach ($r in @("LFT_b11_20", "LFT_bottom10")) {
  Train "$B\$r" "Samsung" "LFT" @("ratio_augmented")
  Train "$B\$r" "Ilsan"   "LFT" @("ratio_augmented")
}
foreach ($r in @("CBC_b21_30", "CBC_b41_50", "CBC_bottom10")) {
  Train "$B\$r" "Samsung" "CBC" @("ratio_augmented")
  Train "$B\$r" "Ilsan"   "CBC" @("ratio_augmented")
}
Write-Output "ALL FNN BAND TRAININGS COMPLETE"
