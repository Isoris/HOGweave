# Memory gate for one python step (lane NLR HOGweave EDF, 2026-12-07): waits until at least -MinFreeMB of physical memory are free
# (polled every 20 s, at most -MaxWaitMin minutes), then runs ONE python process and writes stdout / stderr to the log files.
# It starts nothing when the memory never frees, and it never stops another process.
param([int]$MinFreeMB = 1000, [int]$MaxWaitMin = 30, [string]$Log, [string]$WorkDir, [Parameter(ValueFromRemainingArguments = $true)][string[]]$Cmd)
$t0 = Get-Date
while ($true) {
    $free = [int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory / 1024)
    if ($free -ge $MinFreeMB) { break }
    if (((Get-Date) - $t0).TotalMinutes -ge $MaxWaitMin) { "GATE: NOT STARTED, $free MB free < $MinFreeMB MB after $MaxWaitMin min"; exit 3 }
    Start-Sleep -Seconds 20
}
"GATE: start at $(Get-Date -Format 'HH:mm:ss') with $free MB free (waited $([int]((Get-Date) - $t0).TotalSeconds) s)"
if ($WorkDir) { Set-Location $WorkDir }
$sw = [Diagnostics.Stopwatch]::StartNew()
& python -B -X utf8 @Cmd > "$Log.stdout.txt" 2> "$Log.stderr.txt"
$rc = $LASTEXITCODE
"GATE: exit $rc after $([int]$sw.Elapsed.TotalSeconds) s; free now $([int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory / 1024)) MB"
exit $rc
