<#
.SYNOPSIS
Copy results off a yafu GCE VM, then delete it (VM and disk), so it stops costing anything.

.EXAMPLE
.\gce-down.ps1                       # the only VM; asks before deleting
.\gce-down.ps1 -Name yafu-zen4 -Force
.\gce-down.ps1 -Fetch factor.log,'*.dat','nfs.job'
.\gce-down.ps1 -All -NoFetch -Force  # everything, right now
.\gce-down.ps1 -Stop                 # stop instead (keeps the disk, which still bills)
#>
[CmdletBinding()]
param(
    [string]$Name,
    # Every yafu VM in the project.
    [switch]$All,
    # Files to copy back, relative to ~/yafu on the VM (globs ok; ~/... or /... for elsewhere).
    [string[]]$Fetch,
    [switch]$NoFetch,
    # Stop instead of delete.
    [switch]$Stop,
    # Do not ask for confirmation.
    [switch]$Force
)

$ErrorActionPreference = 'Stop'
. (Join-Path $PSScriptRoot 'gce-common.ps1')

if (-not $Fetch) { $Fetch = $GceConfig.FetchFiles }

Assert-Prereqs
$project = Get-GceProject
if ($All) { $targets = Get-YafuInstances $project } else { $targets = @(Resolve-Instance -Name $Name -Project $project) }
if (-not $targets -or $targets.Count -eq 0) { Write-Step 'No yafu VMs exist; nothing to do.'; return }

$verb = 'Delete'
if ($Stop) { $verb = 'Stop' }
$targets | Format-Table Name, Status, MachineType, Zone, Ip -AutoSize | Out-Host
if (-not $Force) {
    $ans = Read-Host "$verb $(@($targets).Count) VM(s) above? [y/N]"
    if ($ans -notmatch '^(y|yes)$') { Write-Step 'Cancelled.'; return }
}

foreach ($t in $targets) {
    if (-not $NoFetch -and $Fetch) {
        if ($t.Status -ne 'RUNNING') {
            Write-Warn "$($t.Name) is $($t.Status): not fetching results (start it with gce-up.ps1 first if you need them)."
        } else {
            Set-SshHostBlock $t.Name $t.Ip
            $dest = Join-Path $PSScriptRoot "results\$($t.Name)-$(Get-Date -Format 'yyyyMMdd-HHmm')"
            New-Item -ItemType Directory -Force -Path $dest | Out-Null
            Write-Step "Fetching $($Fetch -join ', ') from $($t.Name)"
            $ErrorActionPreference = 'Continue'
            foreach ($f in $Fetch) {
                $remote = $f
                if ($f -notmatch '^[~/]') { $remote = "yafu/$f" }
                & scp -q "$($t.Name):$remote" "$dest\" 2>$null
                if ($LASTEXITCODE -ne 0) { Write-Warn "  nothing copied for $f" }
            }
            $ErrorActionPreference = 'Stop'
            if (@(Get-ChildItem $dest).Count -eq 0) { Remove-Item $dest } else { Write-Note "saved in $dest" }
        }
    }

    if ($Stop) {
        Write-Step "Stopping $($t.Name)"
        Invoke-Gcloud -Arguments @('compute', 'instances', 'stop', $t.Name, "--zone=$($t.Zone)", "--project=$project") | Out-Null
    } else {
        Write-Step "Deleting $($t.Name) and its disk"
        Invoke-Gcloud -Arguments @('compute', 'instances', 'delete', $t.Name, "--zone=$($t.Zone)", "--project=$project",
            '--delete-disks=all', '--quiet') | Out-Null
        Remove-SshHostBlock $t.Name
    }
    Clear-KnownHost $t.Ip
}
Write-Step 'Done.'
