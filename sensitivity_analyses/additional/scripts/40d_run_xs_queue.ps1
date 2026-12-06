# A7 / A8c: run the jobs of a shadow-root manifest through 40c_run_xs_root.ps1,
# ONE trainer process at a time (sequential), in manifest order. Copy of run_repsel_queue.ps1.
# Each job is retried once if the trainer exits non-zero or any expected predictions parquet is
# missing or older than the attempt.
param(
  [Parameter(Mandatory = $true)][string]$RootDir,      # roots_transport | roots_enriched
  [string]$RunGroup = "",                              # optional filter on manifest run_group
  [Parameter(Mandatory = $true)][string]$Tag           # label for the status / queue logs
)
$ErrorActionPreference = "Continue"
$aw = "<additional-analysis folder>"
$runner = Join-Path $aw "scripts\40c_run_xs_root.ps1"
$statusFile = Join-Path $aw ("logs\{0}_jobs_status.csv" -f $Tag)
$queueLog = Join-Path $aw ("logs\{0}_queue.log" -f $Tag)
$man = Import-Csv -LiteralPath (Join-Path $aw ("{0}\manifest.csv" -f $RootDir))
if ($RunGroup -ne "") { $man = @($man | Where-Object { $_.run_group -eq $RunGroup }) }
"root_name,run_group,panel,sites,configurations,categorical,seed,attempt,exit_code,seconds,expected_parquets,present_parquets,ok" | Out-File -LiteralPath $statusFile -Encoding utf8
("# queue {0} START {1} jobs={2}" -f $Tag, (Get-Date).ToString("s"), $man.Count) | Out-File -LiteralPath $queueLog -Encoding utf8
$tq = Get-Date
foreach ($job in $man) {
  $cfgs = @($job.configurations -split '\s+' | Where-Object { $_ -ne "" })
  $sites = @($job.sites -split '\s+' | Where-Object { $_ -ne "" })
  $expected = @()
  foreach ($s in $sites) { foreach ($c in $cfgs) {
    $expected += ("{0}\outputs\predictions\fnn\{1}_{2}_{3}_predictions.parquet" -f $job.root_path, $s, $job.panel, $c) } }
  $ok = $false
  for ($attempt = 1; ($attempt -le 2) -and (-not $ok); $attempt++) {
    # Start a fit only when no
    # other trainer process is running on the machine (waits up to 30 min, then proceeds and logs it).
    $tw = Get-Date
    while (@(Get-CimInstance Win32_Process -Filter "Name='python.exe'" | Where-Object { $_.CommandLine -match '05_train_fnn' }).Count -gt 0) {
      if (((Get-Date) - $tw).TotalMinutes -gt 30) { break }
      Start-Sleep -Seconds 5
    }
    $others = @(Get-CimInstance Win32_Process -Filter "Name='python.exe'" | Where-Object { $_.CommandLine -match '05_train_fnn' }).Count
    ("{0} {1} attempt={2} other_trainer_processes_at_start={3} waited={4}s" -f (Get-Date).ToString("s"), $job.root_name, $attempt, $others,
      [int]((Get-Date) - $tw).TotalSeconds) | Out-File -LiteralPath $queueLog -Encoding utf8 -Append
    $t0 = Get-Date
    $msg = & $runner -RootName $job.root_name -RootDir $RootDir -Sites $job.sites -Panel $job.panel `
      -Configurations $job.configurations -Categorical $job.categorical -PairedGlob $job.paired_glob
    $code = $LASTEXITCODE
    $secs = [int]((Get-Date) - $t0).TotalSeconds
    ("{0} {1} attempt={2} other_trainer_processes_at_end={3}" -f (Get-Date).ToString("s"), $job.root_name, $attempt,
      @(Get-CimInstance Win32_Process -Filter "Name='python.exe'" | Where-Object { $_.CommandLine -match '05_train_fnn' }).Count) |
      Out-File -LiteralPath $queueLog -Encoding utf8 -Append
    $present = @($expected | Where-Object { (Test-Path -LiteralPath $_) -and ((Get-Item -LiteralPath $_).LastWriteTime -ge $t0) }).Count
    $ok = ($code -eq 0) -and ($present -eq $expected.Count)
    ('{0},{1},{2},"{3}","{4}","{5}",{6},{7},{8},{9},{10},{11},{12}' -f $job.root_name, $job.run_group, $job.panel, $job.sites,
      $job.configurations, $job.categorical, $job.seed, $attempt, $code, $secs, $expected.Count, $present, $ok) |
      Out-File -LiteralPath $statusFile -Encoding utf8 -Append
    ("{0} attempt={1} {2} parquets={3}/{4} ok={5}" -f (Get-Date).ToString("s"), $attempt, $msg, $present, $expected.Count, $ok) |
      Out-File -LiteralPath $queueLog -Encoding utf8 -Append
    if (-not $ok -and $attempt -eq 1) {
      Copy-Item -LiteralPath (Join-Path $aw ("logs\{0}.log" -f $job.root_name)) -Destination (Join-Path $aw ("logs\{0}.attempt1.log" -f $job.root_name)) -Force
    }
  }
}
("# queue {0} END {1} total={2}s" -f $Tag, (Get-Date).ToString("s"), [int]((Get-Date) - $tq).TotalSeconds) |
  Out-File -LiteralPath $queueLog -Encoding utf8 -Append
Write-Output ("QUEUE {0} DONE" -f $Tag)
