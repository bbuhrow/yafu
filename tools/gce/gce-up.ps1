<#
.SYNOPSIS
Create (or restart) a yafu dev VM on Google Compute Engine and build yafu on it.

.DESCRIPTION
Picks a machine type for the requested ISA and core count, tries the
configured zones in order until one has capacity, boots it from the yafu-env
image (made by gce-image.ps1), adds a `Host <name>` entry to ~/.ssh/config, and
builds yafu in ~/yafu on the VM for that VM's CPU.

Running it again for an existing VM is safe: a stopped VM is started, and the
source is re-synced and rebuilt.

.EXAMPLE
.\gce-up.ps1                          # zen4, 4 vCPU, your working tree
.\gce-up.ps1 -Isa axion -Cores 8      # ARM (Neoverse V2)
.\gce-up.ps1 -Isa spr -Spot -Zone us-east1
.\gce-up.ps1 -Isa zen4 -MakeArgs 'ECM=1 USE_AVX2=1' -Name yafu-avx2test
.\gce-up.ps1 -MachineType n2d-standard-2 -Source git -Branch master
.\gce-up.ps1 -ListIsa
#>
[CmdletBinding()]
param(
    # ISA / CPU to get (see -ListIsa).  Default from gce-config.ps1.
    [string]$Isa,
    # Minimum vCPUs; rounded up to a size the family offers.
    [int]$Cores = 0,
    [ValidateSet('standard', 'highcpu', 'highmem')][string]$Shape,
    # Exact machine type, overriding -Isa/-Cores/-Shape.
    [string]$MachineType,
    # Zones or regions to try instead of the configured list (e.g. us-east1).
    [string[]]$Zone,
    # VM name; default yafu-<isa>.
    [string]$Name,
    # Spot VM: much cheaper, but GCE may reclaim it at any time (and deletes it).
    [switch]$Spot,
    [ValidateSet('local', 'git', 'none')][string]$Source,
    [string]$Branch,
    [string]$MakeArgs,
    [string]$Targets,
    # Hard limit: GCE deletes the VM after this many hours (0 = no limit).
    [int]$MaxHours = -1,
    # Power off after this many idle minutes (0 = never).
    [int]$IdleMinutes = -1,
    [int]$DiskGb = 0,
    # Set up the VM and source but do not build.
    [switch]$NoBuild,
    # Stream the full make output.
    [switch]$VerboseBuild,
    # Open an ssh session when done.
    [switch]$Connect,
    [switch]$ListIsa
)

$ErrorActionPreference = 'Stop'
. (Join-Path $PSScriptRoot 'gce-common.ps1')

if ($ListIsa) { Show-IsaTable; return }

if (-not $Isa -and -not $MachineType) { $Isa = $GceConfig.DefaultIsa }
if ($Cores -le 0) { $Cores = $GceConfig.DefaultCores }
if (-not $Shape) { $Shape = $GceConfig.DefaultShape }
if (-not $Source) { $Source = $GceConfig.Source }
if (-not $Branch) { $Branch = $GceConfig.Branch }
if (-not $PSBoundParameters.ContainsKey('MakeArgs')) { $MakeArgs = $GceConfig.MakeArgs }
if (-not $Targets) { $Targets = $GceConfig.Targets }
if ($MaxHours -lt 0) { $MaxHours = $GceConfig.MaxHours }
if ($IdleMinutes -lt 0) { $IdleMinutes = $GceConfig.IdleMinutes }
if ($DiskGb -le 0) { $DiskGb = $GceConfig.DiskGb }

Assert-Prereqs
$project = Get-GceProject
$isaInfo = Resolve-Isa -Isa $Isa -MachineType $MachineType
if (-not $Name) { $Name = "yafu-$($isaInfo.Name)" }
if ($Name -notmatch '^[a-z]([-a-z0-9]{0,61}[a-z0-9])?$') {
    throw "Invalid VM name '$Name': lowercase letters, digits and hyphens, starting with a letter."
}
$pubKey = Initialize-SshKey

# ---- existing VM? ----------------------------------------------------------
$existing = Get-YafuInstances $project   # assign first: the helpers return whole arrays
$inst = @($existing | Where-Object { $_.Name -eq $Name }) | Select-Object -First 1
if ($inst) {
    switch ($inst.Status) {
        'RUNNING' { Write-Step "$Name is already running ($($inst.MachineType) in $($inst.Zone))" }
        { $_ -in 'TERMINATED', 'STOPPED', 'SUSPENDED' } {
            Write-Step "Starting stopped VM $Name ($($inst.MachineType) in $($inst.Zone))"
            $verb = 'start'
            if ($inst.Status -eq 'SUSPENDED') { $verb = 'resume' }
            $r = Invoke-Gcloud -Arguments @('compute', 'instances', $verb, $Name, "--zone=$($inst.Zone)", "--project=$project") -AllowFail
            if ($r.ExitCode -ne 0) {
                throw "Could not start ${Name}: $(Get-GcloudErrorSummary $r.Err)`nIf the zone is out of capacity, delete it (gce-down.ps1 -Name $Name) and create it again."
            }
            $inst = Resolve-Instance -Name $Name -Project $project
        }
        default { throw "$Name is $($inst.Status); wait a moment and run again." }
    }
    $zoneUsed = $inst.Zone
    $typeUsed = $inst.MachineType
    $ip = $inst.Ip
} else {
    # ---- create ------------------------------------------------------------
    $imageFamily = Get-ImageFamily $isaInfo.Arch
    $img = Invoke-Gcloud -Arguments @('compute', 'images', 'describe-from-family', $imageFamily, "--project=$project") -Json -AllowFail
    if ($img.ExitCode -ne 0) {
        throw "No image in family '$imageFamily' yet. Build it once with:`n    $PSScriptRoot\gce-image.ps1 -Arch $($isaInfo.Arch)"
    }

    $zones = Resolve-Zones $Zone
    $place = Find-Placement -Family $isaInfo.Family -Cores $Cores -Shape $Shape -MachineType $MachineType -Zones $zones -Project $project
    if (-not $place.Zones) { throw "$($place.MachineType) is not offered in: $($zones -join ', ')" }

    $tmp = New-TempDir
    try {
        $keysFile = Join-Path $tmp 'ssh-keys'
        Write-Utf8NoBom $keysFile "$($GceConfig.SshUser):$pubKey`n"
        $startup = Join-Path $RemoteDir 'instance-startup.sh'

        $created = $null
        foreach ($z in $place.Zones) {
            $what = "$($place.MachineType): $($place.Cpus) vCPU, $($place.MemoryGb) GB"
            if ($Spot) { $what += ', spot' }
            Write-Step "Creating $Name ($what) in $z"
            $ga = @(
                'compute', 'instances', 'create', $Name,
                "--project=$project", "--zone=$z",
                "--machine-type=$($place.MachineType)",
                "--image-family=$imageFamily", "--image-project=$project",
                "--boot-disk-size=$($DiskGb)GB", "--boot-disk-type=$($isaInfo.DiskType)",
                "--labels=purpose=yafu,isa=$($isaInfo.Name)", '--tags=yafu',
                "--metadata=enable-oslogin=FALSE,yafu-idle-minutes=$IdleMinutes",
                "--metadata-from-file=ssh-keys=$keysFile,startup-script=$startup"
            )
            if ($isaInfo.MinCpu) { $ga += "--min-cpu-platform=$($isaInfo.MinCpu)" }
            if ($Spot) { $ga += '--provisioning-model=SPOT' }
            if ($MaxHours -gt 0) { $ga += "--max-run-duration=$($MaxHours)h" }
            if ($Spot -or $MaxHours -gt 0) { $ga += '--instance-termination-action=DELETE' }

            $r = Invoke-Gcloud -Arguments $ga -Json -AllowFail
            if ($r.ExitCode -eq 0) { $created = $r; $zoneUsed = $z; break }
            Write-Warn "not in ${z}: $(Get-GcloudErrorSummary $r.Err)"
            if ($r.Err -match 'unrecognized arguments|Invalid value|argument --|already exists') {
                throw "gcloud rejected the request:`n$($r.Err)"
            }
        }
        if (-not $created) { throw "Could not create $Name in any of: $($place.Zones -join ', ')" }
    } finally {
        Remove-Item -Recurse -Force $tmp -ErrorAction SilentlyContinue
    }
    $typeUsed = $place.MachineType
    $ip = $null
    $vms = ConvertTo-List $created.Data
    $vm = $null
    if ($vms.Count -gt 0) { $vm = $vms[0] }
    if ($vm -and $vm.networkInterfaces -and $vm.networkInterfaces[0].accessConfigs) {
        $ip = $vm.networkInterfaces[0].accessConfigs[0].natIP
    }
    if (-not $ip) { $ip = (Resolve-Instance -Name $Name -Project $project).Ip }
}

# ---- ssh -------------------------------------------------------------------
Set-SshHostBlock $Name $ip
Clear-KnownHost $ip
Wait-Ssh $Name

# ---- source + build --------------------------------------------------------
switch ($Source) {
    'local' {
        & (Join-Path $PSScriptRoot 'gce-sync.ps1') -Name $Name -MakeArgs $MakeArgs -Targets $Targets `
            -NoBuild:$NoBuild -VerboseBuild:$VerboseBuild
    }
    'git' {
        Write-Step "Cloning $($GceConfig.RepoUrl) ($Branch) and building on $Name"
        Copy-ToRemote $Name @((Join-Path $RemoteDir 'build-yafu.sh'))
        $code = Invoke-RemoteBuild -Name $Name -Source git -Repo $GceConfig.RepoUrl -Branch $Branch `
            -MakeArgs $MakeArgs -Targets $Targets -NoBuild:$NoBuild -VerboseBuild:$VerboseBuild
        if ($code -ne 0) { Write-Warn "Remote build failed (exit $code); the VM is up, fix and run gce-sync.ps1 or ssh in." }
    }
    'none' { }
}

# ---- summary ---------------------------------------------------------------
Write-Host ''
Write-Host "Ready: $Name  ($typeUsed in $zoneUsed, $ip)" -ForegroundColor Green
Write-Host "  ssh $Name                                   # yafu is in ~/yafu"
Write-Host "  $PSScriptRoot\gce-sync.ps1 -Name $Name    # push local edits + rebuild"
Write-Host "  $PSScriptRoot\gce-down.ps1 -Name $Name    # fetch results + delete the VM"
if (-not $inst) {
    if ($MaxHours -gt 0) { Write-Note "GCE deletes this VM automatically after $MaxHours h (about $((Get-Date).AddHours($MaxHours).ToString('ddd HH:mm')))." }
    if ($Spot) { Write-Note 'Spot VM: GCE may reclaim (delete) it at any time; copy results off promptly.' }
}
if ($IdleMinutes -gt 0) { Write-Note "Powers off after $IdleMinutes idle minutes (a stopped VM still bills for its disk; gce-up restarts it)." }

if ($Connect) { & ssh $Name }
