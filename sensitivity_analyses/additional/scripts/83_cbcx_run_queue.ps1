# CBC without the red-cell indices (A10): roots_cbcx version of run_repsel_queue.ps1.
# Runs the jobs of roots_cbcx/manifest.csv through 83_cbcx_run_root.ps1.
# Order: locked-seed (20260822) jobs first, then seed-replicate jobs, each in manifest order.
# Job i (0-based in that order) belongs to queue (i mod NQueues). Each job is retried once if
# the trainer exits non-zero or any expected predictions parquet is missing/stale.
param(
  [int]$NQueues = 1,
  [int]$QueueIndex = 0,
  [string]$Exclude = ""      # space-separated root names to skip (already run)
)
$ErrorActionPreference = "Continue"
$aw = "<additional-analysis folder>"
$runner = Join-Path $aw "scripts\83_cbcx_run_root.ps1"
$statusFile = Join-Path $aw ("logs\cbcx_nn_jobs_status_q{0}.csv" -f $QueueIndex)
$queueLog = Join-Path $aw ("logs\cbcx_nn_queue_q{0}.log" -f $QueueIndex)
$skip = @($Exclude -split '\s+' | Where-Object { $_ -ne "" })
$man = Import-Csv -LiteralPath (Join-Path $aw "roots_cbcx\manifest.csv")
$ordered = @($man | Where-Object { $_.seed -eq "20260822" }) + @($man | Where-Object { $_.seed -ne "20260822" })
"root_name,panel,configurations,seed,attempt,exit_code,seconds,expected_parquets,present_parquets,ok" | Out-File -LiteralPath $statusFile -Encoding utf8
("# queue {0}/{1} START {2}" -f $QueueIndex, $NQueues, (Get-Date).ToString("s")) | Out-File -LiteralPath $queueLog -Encoding utf8
$tq = Get-Date
for ($i = 0; $i -lt $ordered.Count; $i++) {
  if (($i % $NQueues) -ne $QueueIndex) { continue }
  $job = $ordered[$i]
  if ($skip -contains $job.root_name) { continue }
  $cfgs = @($job.configurations -split '\s+' | Where-Object { $_ -ne "" })
  $expected = @()
  foreach ($s in @("Samsung", "Ilsan")) { foreach ($c in $cfgs) {
    $expected += ("{0}\outputs\predictions\fnn\{1}_{2}_{3}_predictions.parquet" -f $job.root_path, $s, $job.panel, $c) } }
  $ok = $false
  for ($attempt = 1; ($attempt -le 2) -and (-not $ok); $attempt++) {
    $t0 = Get-Date
    $msg = & $runner -RootName $job.root_name -Panel $job.panel -Configurations $job.configurations -PairedGlob $job.paired_glob
    $code = $LASTEXITCODE
    $secs = [int]((Get-Date) - $t0).TotalSeconds
    $present = @($expected | Where-Object { (Test-Path -LiteralPath $_) -and ((Get-Item -LiteralPath $_).LastWriteTime -ge $t0) }).Count
    $ok = ($code -eq 0) -and ($present -eq $expected.Count)
    ('{0},{1},"{2}",{3},{4},{5},{6},{7},{8},{9}' -f $job.root_name, $job.panel, $job.configurations, $job.seed, $attempt, $code, $secs, $expected.Count, $present, $ok) |
      Out-File -LiteralPath $statusFile -Encoding utf8 -Append
    ("{0} attempt={1} {2} parquets={3}/{4} ok={5}" -f (Get-Date).ToString("s"), $attempt, $msg, $present, $expected.Count, $ok) |
      Out-File -LiteralPath $queueLog -Encoding utf8 -Append
    if (-not $ok -and $attempt -eq 1) {
      Copy-Item -LiteralPath (Join-Path $aw ("logs\{0}.log" -f $job.root_name)) -Destination (Join-Path $aw ("logs\{0}.attempt1.log" -f $job.root_name)) -Force
    }
  }
}
("# queue {0}/{1} END {2} total={3}s" -f $QueueIndex, $NQueues, (Get-Date).ToString("s"), [int]((Get-Date) - $tq).TotalSeconds) |
  Out-File -LiteralPath $queueLog -Encoding utf8 -Append
Write-Output ("QUEUE {0} DONE" -f $QueueIndex)
