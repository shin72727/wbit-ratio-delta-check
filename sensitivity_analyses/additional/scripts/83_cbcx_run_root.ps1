# CBC without the red-cell indices (specification: ../README.md, analysis A10): roots_cbcx version of run_repsel_root.ps1.
# train one shadow root with the LOCKED FNN trainer (adapted from
# band_dose/run_fnn_seed_root.ps1). Nothing is written outside additional_analyses:
# models/ and outputs/ go under --analysis-root (a additional_analyses root).
param(
  [Parameter(Mandatory = $true)][string]$RootName,
  [Parameter(Mandatory = $true)][string]$Panel,
  [Parameter(Mandatory = $true)][string]$Configurations,   # space-separated
  [string]$PairedGlob = ""
)
$ErrorActionPreference = "Continue"
$env:PYTHONPATH = "<analysis root>\python_lib"
$env:PYTHONIOENCODING = "utf-8"
$py = "<python environment>\Scripts\python.exe"
$trainer = "<analysis root>\scripts\05_train_fnn.py"
$rootPath = "<additional-analysis folder>/roots_cbcx/$RootName"
$logDir = "<additional-analysis folder>\logs"
$logFile = Join-Path $logDir ("{0}.log" -f $RootName)
if (-not (Test-Path -LiteralPath $rootPath)) { Write-Output ("ROOT {0} exit=MISSING_ROOT 0s" -f $RootName); exit 2 }
$cfgList = @($Configurations -split '\s+' | Where-Object { $_ -ne "" })
$trainerArgs = @($trainer, "--analysis-root", $rootPath)
if ($PairedGlob -ne "") { $trainerArgs += @("--paired-glob", $PairedGlob) }
$trainerArgs += @("--sites", "Samsung", "Ilsan", "--panels", $Panel, "--configurations") + $cfgList + @("--overwrite")
$t0 = Get-Date
("# {0} START {1}" -f $RootName, $t0.ToString("s")) | Out-File -LiteralPath $logFile -Encoding utf8
("# python {0}" -f (($trainerArgs | ForEach-Object { '"' + $_ + '"' }) -join ' ')) | Out-File -LiteralPath $logFile -Encoding utf8 -Append
& $py @trainerArgs 2>&1 | ForEach-Object { "$_" } | Out-File -LiteralPath $logFile -Encoding utf8 -Append
$code = $LASTEXITCODE
$secs = [int]((Get-Date) - $t0).TotalSeconds
("# {0} END exit={1} {2}s" -f $RootName, $code, $secs) | Out-File -LiteralPath $logFile -Encoding utf8 -Append
Write-Output ("ROOT {0} exit={1} {2}s" -f $RootName, $code, $secs)
exit $code
