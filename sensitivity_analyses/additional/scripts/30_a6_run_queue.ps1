# A6 training-seed variability: run roots_seed/manifest.csv jobs through 30_a6_run_root.ps1.
# Adapted from scripts/run_repsel_queue.ps1.
# Jobs are filtered by kind (gate | main | lftm), ordered gate -> main -> lftm (manifest order
# within kind); job i (0-based in that order) belongs to queue (i mod NQueues). Each job is retried
# once if the trainer exits non-zero or any expected predictions parquet is missing or stale.
param(
  [string]$Kinds = "gate main lftm",
  [int]$NQueues = 1,
  [int]$QueueIndex = 0,
  [string]$Exclude = ""      # space-separated root names to skip (already run)
)
$ErrorActionPreference = "Continue"
$aw = "<additional-analysis folder>"
$runner = Join-Path $aw "scripts\30_a6_run_root.ps1"
$tagName = ($Kinds -replace '\s+', '_')
$statusFile = Join-Path $aw ("logs\30_a6_jobs_status_{0}_q{1}.csv" -f $tagName, $QueueIndex)
$queueLog = Join-Path $aw ("logs\30_a6_queue_{0}_q{1}.log" -f $tagName, $QueueIndex)
$skip = @($Exclude -split '\s+' | Where-Object { $_ -ne "" })
$kindList = @($Kinds -split '\s+' | Where-Object { $_ -ne "" })
$man = Import-Csv -LiteralPath (Join-Path $aw "roots_seed\manifest.csv")
$ordered = @()
foreach ($k in @("gate", "main", "lftm")) { if ($kindList -contains $k) { $ordered += @($man | Where-Object { $_.kind -eq $k }) } }
"root_name,kind,seed,panels,configurations,attempt,exit_code,seconds,expected_parquets,present_parquets,ok" | Out-File -LiteralPath $statusFile -Encoding utf8
("# queue {0}/{1} kinds=[{2}] START {3}" -f $QueueIndex, $NQueues, $Kinds, (Get-Date).ToString("s")) | Out-File -LiteralPath $queueLog -Encoding utf8
$tq = Get-Date
for ($i = 0; $i -lt $ordered.Count; $i++) {
  if (($i % $NQueues) -ne $QueueIndex) { continue }
  $job = $ordered[$i]
  if ($skip -contains $job.root_name) { continue }
  $jobCfgs = @($job.configurations -split '\s+' | Where-Object { $_ -ne "" })
  $jobPanels = @($job.panels -split '\s+' | Where-Object { $_ -ne "" })
  $jobSites = @($job.sites -split '\s+' | Where-Object { $_ -ne "" })
  $expected = @()
  foreach ($s in $jobSites) { foreach ($p in $jobPanels) { foreach ($c in $jobCfgs) {
    $expected += ("{0}\outputs\predictions\fnn\{1}_{2}_{3}_predictions.parquet" -f $job.root_path, $s, $p, $c) } } }
  $ok = $false
  for ($attempt = 1; ($attempt -le 2) -and (-not $ok); $attempt++) {
    $t0 = Get-Date
    $msg = & $runner -RootName $job.root_name -SiteList $job.sites -PanelList $job.panels -ConfigList $job.configurations -GlobPattern $job.paired_glob
    $code = $LASTEXITCODE
    $secs = [int]((Get-Date) - $t0).TotalSeconds
    $present = @($expected | Where-Object { (Test-Path -LiteralPath $_) -and ((Get-Item -LiteralPath $_).LastWriteTime -ge $t0) }).Count
    $ok = ($code -eq 0) -and ($present -eq $expected.Count)
    ('{0},{1},{2},"{3}","{4}",{5},{6},{7},{8},{9},{10}' -f $job.root_name, $job.kind, $job.seed, $job.panels, $job.configurations, $attempt, $code, $secs, $expected.Count, $present, $ok) |
      Out-File -LiteralPath $statusFile -Encoding utf8 -Append
    ("{0} attempt={1} {2} parquets={3}/{4} ok={5}" -f (Get-Date).ToString("s"), $attempt, $msg, $present, $expected.Count, $ok) |
      Out-File -LiteralPath $queueLog -Encoding utf8 -Append
    if (-not $ok -and $attempt -eq 1) {
      Copy-Item -LiteralPath (Join-Path $aw ("logs\30_a6_{0}.log" -f $job.root_name)) -Destination (Join-Path $aw ("logs\30_a6_{0}.attempt1.log" -f $job.root_name)) -Force
    }
  }
}
("# queue {0}/{1} END {2} total={3}s" -f $QueueIndex, $NQueues, (Get-Date).ToString("s"), [int]((Get-Date) - $tq).TotalSeconds) |
  Out-File -LiteralPath $queueLog -Encoding utf8 -Append
Write-Output ("QUEUE {0} [{1}] DONE" -f $QueueIndex, $Kinds)
