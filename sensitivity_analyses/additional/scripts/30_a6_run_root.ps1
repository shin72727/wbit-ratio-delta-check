# A6 training-seed variability: train one config-only seed root with the LOCKED FNN trainer.
# Adapted from run_repsel_root.ps1. Sites, panels, configurations, paired glob and categorical
# predictors are parameters. models/ and outputs/ are written under the root
# (additional_analyses/roots_seed/<RootName>) and a run log under additional_analyses/logs.
param(
  [Parameter(Mandatory = $true)][string]$RootName,
  [Parameter(Mandatory = $true)][string]$SiteList,         # space-separated, e.g. "Samsung Ilsan"
  [Parameter(Mandatory = $true)][string]$PanelList,        # space-separated, e.g. "CBC LFT TFT"
  [Parameter(Mandatory = $true)][string]$ConfigList,       # space-separated
  [Parameter(Mandatory = $true)][string]$GlobPattern,
  [string]$CategoricalList = ""                            # empty = locked trainer default
)
$ErrorActionPreference = "Continue"
$env:PYTHONPATH = "<analysis root>\python_lib"
$env:PYTHONIOENCODING = "utf-8"
$env:PYTHONDONTWRITEBYTECODE = "1"
$py = "<python environment>\Scripts\python.exe"
$trainer = "<analysis root>\scripts\05_train_fnn.py"
$rootPath = "<additional-analysis folder>/roots_seed/$RootName"
$logDir = "<additional-analysis folder>\logs"
$logFile = Join-Path $logDir ("30_a6_{0}.log" -f $RootName)
if (-not (Test-Path -LiteralPath $rootPath)) { Write-Output ("ROOT {0} exit=MISSING_ROOT 0s" -f $RootName); exit 2 }
$siteArgs = @($SiteList -split '\s+' | Where-Object { $_ -ne "" })
$panelArgs = @($PanelList -split '\s+' | Where-Object { $_ -ne "" })
$cfgArgs = @($ConfigList -split '\s+' | Where-Object { $_ -ne "" })
$trainerArgs = @($trainer, "--analysis-root", $rootPath, "--paired-glob", $GlobPattern)
$trainerArgs += @("--sites") + $siteArgs + @("--panels") + $panelArgs + @("--configurations") + $cfgArgs
if ($CategoricalList -ne "") {
  $catArgs = @($CategoricalList -split '\s+' | Where-Object { $_ -ne "" })
  $trainerArgs += @("--categorical") + $catArgs
}
$trainerArgs += @("--overwrite")
$t0 = Get-Date
("# {0} START {1}" -f $RootName, $t0.ToString("s")) | Out-File -LiteralPath $logFile -Encoding utf8
("# python {0}" -f (($trainerArgs | ForEach-Object { '"' + $_ + '"' }) -join ' ')) | Out-File -LiteralPath $logFile -Encoding utf8 -Append
& $py @trainerArgs 2>&1 | ForEach-Object { "$_" } | Out-File -LiteralPath $logFile -Encoding utf8 -Append
$code = $LASTEXITCODE
$secs = [int]((Get-Date) - $t0).TotalSeconds
("# {0} END exit={1} {2}s" -f $RootName, $code, $secs) | Out-File -LiteralPath $logFile -Encoding utf8 -Append
Write-Output ("ROOT {0} exit={1} {2}s" -f $RootName, $code, $secs)
exit $code
