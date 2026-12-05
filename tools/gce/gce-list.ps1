<#
.SYNOPSIS
List yafu VMs (anything still costing money) and yafu-env images.
#>
[CmdletBinding()]
param()

$ErrorActionPreference = 'Stop'
. (Join-Path $PSScriptRoot 'gce-common.ps1')

Assert-Prereqs
$project = Get-GceProject

$vms = Get-YafuInstances $project
Write-Step "VMs in $project"
if ($vms.Count -eq 0) { Write-Note 'none' } else {
    $vms | Format-Table Name, Status, Isa, MachineType, Zone, Ip, Spot, Created -AutoSize | Out-Host
    if (@($vms | Where-Object { $_.Status -ne 'RUNNING' }).Count) {
        Write-Note 'Stopped VMs bill only for their disk; gce-down.ps1 deletes them.'
    }
}

$r = Invoke-Gcloud -Arguments @('compute', 'images', 'list', "--project=$project", '--no-standard-images') -Json
$all = ConvertTo-List $r.Data
$imgs = @($all | Where-Object { $_.family -like "$($GceConfig.ImagePrefix)-*" } |
    Sort-Object family, creationTimestamp)
Write-Step 'Images'
if (-not $imgs) { Write-Note 'none (build one with gce-image.ps1)' } else {
    $imgs | Select-Object name, family, status,
        @{ n = 'StoredGB'; e = { [math]::Round([double]$_.archiveSizeBytes / 1GB, 1) } },
        @{ n = 'Created'; e = { $_.creationTimestamp } } |
        Format-Table -AutoSize | Out-Host
}
