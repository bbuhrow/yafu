<#
.SYNOPSIS
Build the yafu-env base image (Ubuntu 24.04 + toolchain + GMP + GMP-ECM) that gce-up.ps1 boots from.

.DESCRIPTION
Run once per architecture, and again whenever you want newer GMP, GMP-ECM or
compilers.  Takes about 15-30 minutes; there is nothing to watch.  It creates a
temporary builder VM, builds everything there (output is followed on the
serial console), turns the builder's disk into an image in the family
yafu-env-x86-64 or yafu-env-arm64, deletes the builder, and deletes older
images in the family beyond -KeepOld.

The first run also enables the Compute Engine API and adds a firewall rule
that allows ssh to VMs tagged 'yafu'.

Storing an image costs about $0.05 per GB-month (a few cents a month here).

.EXAMPLE
.\gce-image.ps1                 # x86-64
.\gce-image.ps1 -Arch both
.\gce-image.ps1 -Arch arm64 -SkipChecks
#>
[CmdletBinding()]
param(
    [ValidateSet('x86_64', 'arm64', 'both')][string]$Arch = 'x86_64',
    # Builder machine type (default from gce-config.ps1).
    [string]$MachineType,
    [string[]]$Zone,
    # Older images to keep in each family besides the new one.
    [int]$KeepOld = 1,
    # Skip 'make check' for GMP and GMP-ECM (saves ~10 minutes).
    [switch]$SkipChecks,
    # Leave the builder VM running (for debugging a failed build).
    [switch]$KeepBuilder,
    [int]$TimeoutMinutes = 90
)

$ErrorActionPreference = 'Stop'
. (Join-Path $PSScriptRoot 'gce-common.ps1')

Assert-Prereqs
$project = Get-GceProject
$zones = Resolve-Zones $Zone

# ---- one-time project setup -------------------------------------------------
Write-Step "Checking project $project"
$r = Invoke-Gcloud -Arguments @('services', 'list', '--enabled', "--project=$project", '--filter=config.name=compute.googleapis.com') -Json -AllowFail
if ($r.ExitCode -ne 0 -or (ConvertTo-List $r.Data).Count -eq 0) {
    Write-Step 'Enabling the Compute Engine API (first time only, takes a minute)'
    Invoke-Gcloud -Arguments @('services', 'enable', 'compute.googleapis.com', "--project=$project") | Out-Null
}
$r = Invoke-Gcloud -Arguments @('compute', 'firewall-rules', 'describe', 'yafu-allow-ssh', "--project=$project") -Json -AllowFail
if ($r.ExitCode -ne 0) {
    Write-Step "Adding firewall rule yafu-allow-ssh (tcp:22 to VMs tagged 'yafu'; key-only logins)"
    Invoke-Gcloud -Arguments @('compute', 'firewall-rules', 'create', 'yafu-allow-ssh', "--project=$project",
        '--network=default', '--allow=tcp:22', '--target-tags=yafu', '--source-ranges=0.0.0.0/0',
        '--description=ssh to yafu dev VMs, added by tools/gce/gce-image.ps1') | Out-Null
}

function Build-Image([string]$TargetArch) {
    if ($TargetArch -eq 'arm64') {
        $base = $GceConfig.BaseImageArm; $mt = $GceConfig.BuilderArm; $gceArch = 'ARM64'; $tag = 'arm64'
    } else {
        $base = $GceConfig.BaseImageX86; $mt = $GceConfig.BuilderX86; $gceArch = 'X86_64'; $tag = 'x86-64'
    }
    if ($MachineType) { $mt = $MachineType }
    $family = Get-ImageFamily $TargetArch
    $builder = "yafu-image-builder-$tag"
    $fam = ($mt -split '-')[0]

    $place = Find-Placement -MachineType $mt -Zones $zones -Project $project
    if (-not $place.Zones) { throw "$mt is not offered in: $($zones -join ', ')" }

    $meta = "gmp-version=$($GceConfig.GmpVersion),ecm-tag=$($GceConfig.EcmTag)"
    if ($SkipChecks) { $meta += ',skip-checks=1' }
    $setup = Join-Path $RemoteDir 'image-setup.sh'

    $zoneUsed = $null
    foreach ($z in $place.Zones) {
        Write-Step "Creating builder $builder ($mt, $base) in $z"
        $r = Invoke-Gcloud -Arguments @(
            'compute', 'instances', 'create', $builder, "--project=$project", "--zone=$z",
            "--machine-type=$mt", "--image-family=$base", '--image-project=ubuntu-os-cloud',
            '--boot-disk-size=20GB', "--boot-disk-type=$(Get-DiskType $fam $null)",
            '--labels=purpose=yafu-image', "--metadata=$meta",
            "--metadata-from-file=startup-script=$setup",
            # safety net in case this script is interrupted
            '--max-run-duration=3h', '--instance-termination-action=DELETE'
        ) -AllowFail
        if ($r.ExitCode -eq 0) { $zoneUsed = $z; break }
        Write-Warn "not in ${z}: $(Get-GcloudErrorSummary $r.Err)"
        if ($r.Err -match 'already exists') {
            throw "$builder already exists (a previous run?). Delete it: gcloud compute instances delete $builder --zone=<zone>"
        }
    }
    if (-not $zoneUsed) { throw "Could not create the builder in any of: $($place.Zones -join ', ')" }

    $ok = $false
    try {
        Write-Step "Building (about 15-30 minutes); progress from the builder's console:"
        $next = 0
        $deadline = (Get-Date).AddMinutes($TimeoutMinutes)
        $result = $null
        while (-not $result) {
            if ((Get-Date) -gt $deadline) { throw "Timed out after $TimeoutMinutes minutes." }
            Start-Sleep -Seconds 20
            $s = Invoke-Gcloud -Arguments @('compute', 'instances', 'get-serial-port-output', $builder,
                "--zone=$zoneUsed", "--project=$project", "--start=$next") -Json -AllowFail
            if ($s.ExitCode -ne 0 -or -not $s.Data) { continue }
            $next = $s.Data.next
            foreach ($line in ($s.Data.contents -split "`n")) {
                if ($line -match 'YAFU-IMAGE-FAILED(.*)$') { Write-Warn "FAILED$($Matches[1])"; $result = 'failed' }
                elseif ($line -match 'YAFU-IMAGE-DONE') { $result = 'done' }
                elseif ($line -match 'yafu-image: (.*)$') { Write-Note $Matches[1].TrimEnd() }
            }
        }
        if ($result -ne 'done') {
            throw "Image build failed. Rerun with -KeepBuilder to inspect it (ssh is not set up on the builder; use 'gcloud compute ssh $builder --zone=$zoneUsed')."
        }

        Write-Step 'Stopping the builder'
        Invoke-Gcloud -Arguments @('compute', 'instances', 'stop', $builder, "--zone=$zoneUsed", "--project=$project") | Out-Null

        $imgName = "$family-$(Get-Date -Format 'yyyyMMdd-HHmm')"
        Write-Step "Creating image $imgName (family $family)"
        Invoke-Gcloud -Arguments @('compute', 'images', 'create', $imgName, "--project=$project",
            "--source-disk=$builder", "--source-disk-zone=$zoneUsed", "--family=$family",
            "--architecture=$gceArch", '--labels=purpose=yafu-image',
            "--description=Ubuntu 24.04 + GMP $($GceConfig.GmpVersion) + GMP-ECM $($GceConfig.EcmTag), by tools/gce/gce-image.ps1") | Out-Null
        $ok = $true

        $r = Invoke-Gcloud -Arguments @('compute', 'images', 'list', "--project=$project", '--no-standard-images') -Json
        $all = ConvertTo-List $r.Data
        $old = @($all | Where-Object { $_.family -eq $family } |
            Sort-Object creationTimestamp -Descending | Select-Object -Skip (1 + $KeepOld))
        foreach ($i in $old) {
            Write-Step "Deleting old image $($i.name)"
            Invoke-Gcloud -Arguments @('compute', 'images', 'delete', $i.name, "--project=$project", '--quiet') | Out-Null
        }
    } finally {
        if ($KeepBuilder) {
            Write-Warn "Builder $builder left in $zoneUsed; delete it when done: gcloud compute instances delete $builder --zone=$zoneUsed"
        } else {
            Write-Step "Deleting the builder"
            $d = Invoke-Gcloud -Arguments @('compute', 'instances', 'delete', $builder, "--zone=$zoneUsed",
                "--project=$project", '--delete-disks=all', '--quiet') -AllowFail
            if ($d.ExitCode -ne 0) { Write-Warn "Could not delete $builder; delete it by hand: $(Get-GcloudErrorSummary $d.Err)" }
        }
    }
    if ($ok) { Write-Host "Image ready: family $family" -ForegroundColor Green }
}

$arches = @($Arch)
if ($Arch -eq 'both') { $arches = @('x86_64', 'arm64') }
foreach ($a in $arches) { Build-Image $a }
