# A7 / A8c: train one shadow root with the LOCKED FNN trainer.
# Copy of run_repsel_root.ps1 with the root directory, site list, panel and --categorical passed
# as parameters. Nothing is written outside
# additional_analyses: models/ and outputs/ go under --analysis-root. PYTHONDONTWRITEBYTECODE=1 so
# that importing the locked trainer never writes into the locked scripts folder
# (no effect on training).
param(
  [Parameter(Mandatory = $true)][string]$RootName,
  [Parameter(Mandatory = $true)][string]$RootDir,          # e.g. roots_transport
  [Parameter(Mandatory = $true)][string]$Sites,            # space-separated
  [Parameter(Mandatory = $true)][string]$Panel,
  [Parameter(Mandatory = $true)][string]$Configurations,   # space-separated
  [Parameter(Mandatory = $true)][string]$Categorical,      # space-separated
  [string]$PairedGlob = ""
)
$ErrorActionPreference = "Continue"
$env:PYTHONPATH = "<analysis root>\python_lib"
$env:PYTHONIOENCODING = "utf-8"
$env:PYTHONDONTWRITEBYTECODE = "1"
$py = "<python environment>\Scripts\python.exe"
$trainer = "<analysis root>\scripts\05_train_fnn.py"
$rootPath = "<additional-analysis folder>/$RootDir/$RootName"
$logDir = "<additional-analysis folder>\logs"
$logFile = Join-Path $logDir ("{0}.log" -f $RootName)
if (-not (Test-Path -LiteralPath $rootPath)) { Write-Output ("ROOT {0} exit=MISSING_ROOT 0s" -f $RootName); exit 2 }
$siteList = @($Sites -split '\s+' | Where-Object { $_ -ne "" })
$cfgList = @($Configurations -split '\s+' | Where-Object { $_ -ne "" })
$catList = @($Categorical -split '\s+' | Where-Object { $_ -ne "" })
$trainerArgs = @($trainer, "--analysis-root", $rootPath)
if ($PairedGlob -ne "") { $trainerArgs += @("--paired-glob", $PairedGlob) }
$trainerArgs += @("--sites") + $siteList + @("--panels", $Panel, "--configurations") + $cfgList
$trainerArgs += @("--categorical") + $catList + @("--overwrite")
$t0 = Get-Date
("# {0} START {1}" -f $RootName, $t0.ToString("s")) | Out-File -LiteralPath $logFile -Encoding utf8
("# python {0}" -f (($trainerArgs | ForEach-Object { '"' + $_ + '"' }) -join ' ')) | Out-File -LiteralPath $logFile -Encoding utf8 -Append
& $py @trainerArgs 2>&1 | ForEach-Object { "$_" } | Out-File -LiteralPath $logFile -Encoding utf8 -Append
$code = $LASTEXITCODE
$secs = [int]((Get-Date) - $t0).TotalSeconds
("# {0} END exit={1} {2}s" -f $RootName, $code, $secs) | Out-File -LiteralPath $logFile -Encoding utf8 -Append
Write-Output ("ROOT {0} exit={1} {2}s" -f $RootName, $code, $secs)
exit $code
