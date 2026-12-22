# Retrains, with --overwrite, the baseline root VALIDATE_top10 (all four site-panel strata, both
# configurations, one trainer invocation) and the 10-ratio band roots with the locked trainer. These
# predictions are evaluated by 05_fnn_dose.R (Figure 3, Supplemental Table 8); 04_check_fnn_validation.R
# compares the baseline retraining with the locked predictions. VALIDATE_top10 is also reused by the
# additional analyses (Supplemental Tables 10, 11 and 14).
$ErrorActionPreference = "Continue"
$env:PYTHONPATH = "<analysis root>\python_lib"
$py = "<python environment>\Scripts\python.exe"
$trainer = "<analysis root>\scripts\05_train_fnn.py"
$B = "<rank-band folder>\roots"

function TrainRoot($root, $panels) {
  $t0 = Get-Date
  & $py $trainer --analysis-root $root --sites Samsung Ilsan --panels @($panels) `
    --configurations ratio_augmented --overwrite 2>&1 | Select-Object -Last 1
  Write-Output ("ROOT {0} [{1}] exit={2} {3}s" -f (Split-Path $root -Leaf), ($panels -join "+"), $LASTEXITCODE, [int]((Get-Date) - $t0).TotalSeconds)
}

# baseline: all four strata, both configurations, one invocation
$t0 = Get-Date
& $py $trainer --analysis-root "$B\VALIDATE_top10" --sites Samsung Ilsan `
  --panels CBC LFT --configurations conventional ratio_augmented --overwrite 2>&1 |
  Select-Object -Last 1
Write-Output ("ROOT VALIDATE_top10 [all] exit={0} {1}s" -f $LASTEXITCODE, [int]((Get-Date) - $t0).TotalSeconds)

TrainRoot "$B\LFT_b11_20"   @("LFT")
TrainRoot "$B\LFT_bottom10" @("LFT")
TrainRoot "$B\CBC_b21_30"   @("CBC")
TrainRoot "$B\CBC_b41_50"   @("CBC")
TrainRoot "$B\CBC_bottom10" @("CBC")
Write-Output "RETRAINING COMPLETE"
