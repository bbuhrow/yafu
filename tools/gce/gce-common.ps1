# gce-common.ps1 -- helpers shared by the gce-*.ps1 scripts (dot-sourced).
# Works in Windows PowerShell 5.1 and PowerShell 7.

. (Join-Path $PSScriptRoot 'gce-config.ps1')

$RemoteDir  = Join-Path $PSScriptRoot 'remote'
$KnownHosts = "$($GceConfig.SshKey)_known_hosts"
$HyperdiskFamilies = @('c4', 'c4a', 'c4d', 'n4', 'n4a', 'n4d', 'c3a', 'm4', 'x4')

function Write-Step([string]$Message) { Write-Host "==> $Message" -ForegroundColor Cyan }
function Write-Note([string]$Message) { Write-Host "    $Message" -ForegroundColor DarkGray }
function Write-Warn([string]$Message) { Write-Host "    $Message" -ForegroundColor Yellow }

function Write-Utf8NoBom([string]$Path, [string]$Text) {
    [IO.File]::WriteAllText($Path, $Text, (New-Object System.Text.UTF8Encoding($false)))
}

function ConvertTo-B64([string]$Text) {
    [Convert]::ToBase64String([Text.Encoding]::UTF8.GetBytes($Text))
}

# Windows PowerShell's ConvertFrom-Json hands back JSON arrays as a single
# pipeline object; this flattens them so pipelines see the elements.
function ConvertTo-List($Data) {
    $list = @()
    if ($null -ne $Data) { foreach ($x in $Data) { $list += $x } }
    return ,$list
}

function New-TempDir {
    $d = Join-Path ([IO.Path]::GetTempPath()) ('yafu-gce-' + [guid]::NewGuid().ToString('N').Substring(0, 12))
    New-Item -ItemType Directory -Path $d | Out-Null
    return $d
}

function Assert-Prereqs {
    if (-not (Get-Command gcloud.cmd -ErrorAction SilentlyContinue)) {
        throw "gcloud not found. Install the Google Cloud CLI (winget install Google.CloudSDK), open a new terminal, and run 'gcloud init'."
    }
    foreach ($t in 'ssh', 'scp', 'ssh-keygen', 'git') {
        if (-not (Get-Command $t -ErrorAction SilentlyContinue)) {
            throw "$t not found on PATH (ssh/scp/ssh-keygen come with the Windows 'OpenSSH Client' feature)."
        }
    }
}

# Run gcloud, keeping stdout and stderr apart.  Returns an object with
# ExitCode, Out, Err and (with -Json) Data.  Throws on failure unless -AllowFail.
# Calls gcloud.cmd explicitly: plain `gcloud` in PowerShell resolves to the
# SDK's gcloud.ps1 wrapper, which needs script execution enabled and reports
# stderr and exit codes differently.  Arguments avoid characters cmd.exe
# would mangle: output is always JSON, and filters never use ^ or
# parentheses without spaces.
function Invoke-Gcloud {
    param([Parameter(Mandatory = $true)][string[]]$Arguments, [switch]$Json, [switch]$AllowFail)
    $ErrorActionPreference = 'Continue'
    if ($Json) { $Arguments = $Arguments + '--format=json' }
    $all = & gcloud.cmd @Arguments 2>&1
    $code = $LASTEXITCODE
    $out = @($all | Where-Object { $_ -isnot [System.Management.Automation.ErrorRecord] } | ForEach-Object { "$_" })
    $err = @($all | Where-Object { $_ -is [System.Management.Automation.ErrorRecord] } | ForEach-Object { $_.Exception.Message })
    $r = [pscustomobject]@{ ExitCode = $code; Out = ($out -join "`n"); Err = ($err -join "`n"); Data = $null }
    if ($code -ne 0) {
        if ($AllowFail) { return $r }
        throw "gcloud $($Arguments -join ' ') failed (exit $code):`n$($r.Err)"
    }
    if ($Json -and $r.Out.Trim()) { $r.Data = $r.Out | ConvertFrom-Json }
    return $r
}

# The interesting lines of a gcloud error, for one-line reporting.
function Get-GcloudErrorSummary([string]$Err) {
    $lines = @($Err -split "`n" | ForEach-Object { $_.Trim() } |
        Where-Object { $_ -match '^(- |ERROR)' } | Select-Object -First 2)
    if (-not $lines) { $lines = @(($Err -split "`n" | Where-Object { $_.Trim() } | Select-Object -Last 1)) }
    return ($lines -join ' ')
}

function Get-GceProject {
    if ($GceConfig.Project) { return $GceConfig.Project }
    $r = Invoke-Gcloud -Arguments @('config', 'get-value', 'project') -AllowFail
    $p = @($r.Out -split "`n" | ForEach-Object { $_.Trim() } | Where-Object { $_ }) | Select-Object -Last 1
    if (-not $p -or $p -eq '(unset)') {
        throw "No GCP project set. Run 'gcloud init' (or 'gcloud config set project ID'), or set Project in gce-config.ps1."
    }
    return $p
}

function Get-DiskType([string]$Family, $IsaEntry) {
    if ($IsaEntry -and $IsaEntry.DiskType) { return $IsaEntry.DiskType }
    if ($HyperdiskFamilies -contains $Family) { return 'hyperdisk-balanced' }
    return 'pd-balanced'
}

function Get-ImageFamily([string]$Arch) {
    if ($Arch -eq 'arm64') { return "$($GceConfig.ImagePrefix)-arm64" }
    return "$($GceConfig.ImagePrefix)-x86-64"
}

function Show-IsaTable {
    Write-Host "ISA names for -Isa (family = GCE machine family):"
    foreach ($k in $GceIsaTable.Keys) {
        $e = $GceIsaTable[$k]
        Write-Host ("  {0,-12} {1,-5} {2,-7} {3}" -f $k, $e.Family, $e.Arch, $e.Desc)
    }
    $al = @($GceIsaAlias.Keys | Sort-Object | ForEach-Object { "$_=$($GceIsaAlias[$_])" })
    Write-Host "Aliases: $($al -join ', ')"
    Write-Host "Or pass -MachineType directly (e.g. n2d-standard-4) for anything not listed."
}

# -Isa name (or alias) -> table entry; or derive one from -MachineType.
function Resolve-Isa([string]$Isa, [string]$MachineType) {
    if (-not $Isa -and $MachineType) {
        $fam = ($MachineType -split '-')[0]
        foreach ($k in $GceIsaTable.Keys) {
            if ($GceIsaTable[$k].Family -eq $fam) { $Isa = $k; break }
        }
        if (-not $Isa) {
            $arch = 'x86_64'
            if ($fam -match '^(t2a|c4a|n4a|c3a)$') { $arch = 'arm64' }
            return [pscustomobject]@{ Name = $fam; Family = $fam; Arch = $arch; MinCpu = $null
                                      DiskType = (Get-DiskType $fam $null); Desc = $MachineType }
        }
    }
    $k = $Isa.ToLower()
    if ($GceIsaAlias.Contains($k)) { $k = $GceIsaAlias[$k] }
    if (-not $GceIsaTable.Contains($k)) {
        Show-IsaTable
        throw "Unknown ISA '$Isa'."
    }
    $e = $GceIsaTable[$k]
    return [pscustomobject]@{ Name = $k; Family = $e.Family; Arch = $e.Arch; MinCpu = $e.MinCpu
                              DiskType = (Get-DiskType $e.Family $e); Desc = $e.Desc }
}

# Zones list: explicit zones, regions (expanded to their zones), or the config.
function Resolve-Zones([string[]]$Zone) {
    if (-not $Zone) { return ,@($GceConfig.Zones) }
    $out = @()
    foreach ($z in ($Zone -split ',')) {
        $z = $z.Trim()
        if (-not $z) { continue }
        if ($z -match '^[a-z]+-[a-z]+\d+$') {
            $inConfig = @($GceConfig.Zones | Where-Object { $_ -like "$z-*" })
            if ($inConfig) { $out += $inConfig } else { $out += @('a', 'b', 'c', 'd', 'f' | ForEach-Object { "$z-$_" }) }
        } else { $out += $z }
    }
    return ,$out
}

# Pick a machine type and the zones (in preference order) that offer it.
# With -MachineType that exact type; otherwise the smallest <family>-<shape>-N
# with N >= Cores.
function Find-Placement {
    param([string]$Family, [int]$Cores, [string]$Shape, [string]$MachineType,
          [string[]]$Zones, [string]$Project)
    $filter = "zone:( $($Zones -join ' ') )"
    if ($MachineType) { $filter += " AND name=$MachineType" } else { $filter += " AND name~$Family-" }
    $r = Invoke-Gcloud -Arguments @('compute', 'machine-types', 'list', "--project=$Project", "--filter=$filter") -Json
    $types = ConvertTo-List $r.Data

    if ($MachineType) {
        $cands = @($types | Where-Object { $_.name -eq $MachineType })
        if (-not $cands) { throw "Machine type $MachineType is not offered in any of: $($Zones -join ', ')" }
    } else {
        $cands = @($types | Where-Object { $_.name -match "^$([regex]::Escape($Family))-$Shape-\d+$" })
        if (-not $cands -and $Shape -ne 'standard') {
            Write-Warn "$Family has no '$Shape' shapes here; using standard."
            $cands = @($types | Where-Object { $_.name -match "^$([regex]::Escape($Family))-standard-\d+$" })
        }
        if (-not $cands) { throw "No $Family-$Shape-* machine types in any of: $($Zones -join ', ')" }
        $bySize = @($cands | Sort-Object { [int]$_.guestCpus })
        $fit = @($bySize | Where-Object { [int]$_.guestCpus -ge $Cores })
        if ($fit) { $pick = $fit[0].name } else {
            $pick = $bySize[-1].name
            Write-Warn "No $Family shape with $Cores+ vCPUs; using the largest, $pick."
        }
        $cands = @($cands | Where-Object { $_.name -eq $pick })
    }

    $zonesFor = @()
    foreach ($z in $Zones) {
        if (@($cands | Where-Object { ($_.zone -split '/')[-1] -eq $z })) { $zonesFor += $z }
    }
    return [pscustomobject]@{
        MachineType = $cands[0].name
        Cpus        = [int]$cands[0].guestCpus
        MemoryGb    = [math]::Round([double]$cands[0].memoryMb / 1024, 1)
        Zones       = $zonesFor
    }
}

function Get-YafuInstances([string]$Project) {
    $r = Invoke-Gcloud -Arguments @('compute', 'instances', 'list', "--project=$Project", '--filter=labels.purpose=yafu') -Json
    $list = @()
    foreach ($i in (ConvertTo-List $r.Data)) {
        $ip = $null
        if ($i.networkInterfaces -and $i.networkInterfaces[0].accessConfigs) {
            $ip = $i.networkInterfaces[0].accessConfigs[0].natIP
        }
        $isa = $null
        if ($i.labels) { $isa = $i.labels.isa }
        $list += [pscustomobject]@{
            Name        = $i.name
            Status      = $i.status
            Isa         = $isa
            MachineType = ($i.machineType -split '/')[-1]
            Zone        = ($i.zone -split '/')[-1]
            Ip          = $ip
            Spot        = ($i.scheduling.provisioningModel -eq 'SPOT')
            Created     = $i.creationTimestamp
        }
    }
    return ,$list
}

function Resolve-Instance([string]$Name, [string]$Project) {
    $all = Get-YafuInstances $Project
    if ($Name) {
        $m = @($all | Where-Object { $_.Name -eq $Name })
        if (-not $m) {
            $names = @($all | ForEach-Object { $_.Name }) -join ', '
            if (-not $names) { $names = 'none' }
            throw "No yafu instance named '$Name' (existing: $names)."
        }
        return $m[0]
    }
    if ($all.Count -eq 1) { return $all[0] }
    if ($all.Count -eq 0) { throw 'No yafu instances exist. Start one with gce-up.ps1.' }
    throw "Several yafu instances exist ($(@($all | ForEach-Object { $_.Name }) -join ', ')); pass -Name."
}

function Initialize-SshKey {
    $key = $GceConfig.SshKey
    if (-not (Test-Path $key)) {
        Write-Step "Creating SSH key $key"
        $dir = Split-Path $key
        if (-not (Test-Path $dir)) { New-Item -ItemType Directory -Path $dir | Out-Null }
        # Start-Process with one argument string: the only way to pass an empty
        # -N "" that works in both Windows PowerShell and PowerShell 7.
        $exe = (Get-Command ssh-keygen).Source
        $p = Start-Process -FilePath $exe -ArgumentList "-q -t ed25519 -C yafu-gce -N `"`" -f `"$key`"" -NoNewWindow -Wait -PassThru
        if ($p.ExitCode -ne 0) { throw 'ssh-keygen failed' }
    }
    return (Get-Content "$key.pub" -Raw).Trim()
}

function Get-SshConfigPath { Join-Path $HOME '.ssh\config' }

function Remove-SshHostBlock([string]$Name) {
    $p = Get-SshConfigPath
    if (-not (Test-Path $p)) { return }
    $t = [IO.File]::ReadAllText($p)
    $n = [regex]::Escape($Name)
    $re = "(?ms)^# BEGIN yafu-gce $n(?:[ \t][^\r\n]*)?\r?\n.*?^# END yafu-gce $n[ \t]*(?:\r?\n|\z)"
    $new = [regex]::Replace($t, $re, '')
    if ($new -ne $t) { Write-Utf8NoBom $p $new }
}

# Managed Host block in ~/.ssh/config, so `ssh <name>`, scp and VS Code
# Remote-SSH all work.  The IP changes on every create/start.
function Set-SshHostBlock([string]$Name, [string]$Ip) {
    if (-not $Ip) { throw "$Name has no external IP." }
    Remove-SshHostBlock $Name
    $p = Get-SshConfigPath
    $dir = Split-Path $p
    if (-not (Test-Path $dir)) { New-Item -ItemType Directory -Path $dir | Out-Null }
    $t = ''
    if (Test-Path $p) { $t = [IO.File]::ReadAllText($p) }
    if ($t -and -not $t.EndsWith("`n")) { $t += "`n" }
    $key = $GceConfig.SshKey -replace '\\', '/'
    $kh = $KnownHosts -replace '\\', '/'
    $block = @(
        "# BEGIN yafu-gce $Name  (written by tools/gce/gce-up.ps1, removed by gce-down.ps1)"
        "Host $Name"
        "    HostName $Ip"
        "    User $($GceConfig.SshUser)"
        "    IdentityFile `"$key`""
        "    IdentitiesOnly yes"
        "    StrictHostKeyChecking no"
        "    UserKnownHostsFile `"$kh`""
        "    LogLevel ERROR"
        "    ServerAliveInterval 60"
        "# END yafu-gce $Name"
        ''
    ) -join "`n"
    Write-Utf8NoBom $p ($t + $block)
}

# Ephemeral IPs get reused by other VMs; drop any old host key for this one.
function Clear-KnownHost([string]$Ip) {
    $ErrorActionPreference = 'Continue'
    if ($Ip -and (Test-Path $KnownHosts)) { & ssh-keygen -R $Ip -f $KnownHosts *> $null }
}

function Wait-Ssh([string]$Name, [int]$TimeoutSec = 300) {
    $ErrorActionPreference = 'Continue'
    Write-Step "Waiting for ssh on $Name"
    $deadline = (Get-Date).AddSeconds($TimeoutSec)
    while ((Get-Date) -lt $deadline) {
        & ssh -o BatchMode=yes -o ConnectTimeout=8 $Name true 2>$null
        if ($LASTEXITCODE -eq 0) { return }
        Start-Sleep -Seconds 5
    }
    throw "Timed out after $TimeoutSec s waiting for ssh on $Name."
}

# Run a command on the instance, streaming its output; returns the exit code.
function Invoke-Remote([string]$Name, [string]$Command) {
    $ErrorActionPreference = 'Continue'
    & ssh $Name $Command | Out-Host
    return $LASTEXITCODE
}

function Copy-ToRemote([string]$Name, [string[]]$Files) {
    $ErrorActionPreference = 'Continue'
    & scp -q @Files "${Name}:"
    if ($LASTEXITCODE -ne 0) { throw "scp to $Name failed." }
}

function Invoke-RemoteBuild {
    param([string]$Name, [string]$Source, [string]$MakeArgs, [string]$Targets,
          [string]$Repo, [string]$Branch, [switch]$NoBuild, [switch]$VerboseBuild)
    $cmd = "bash ~/build-yafu.sh --source $Source"
    if ($Source -eq 'git') { $cmd += " --repo $Repo --branch $Branch" }
    if ($MakeArgs) { $cmd += " --make-b64 $(ConvertTo-B64 $MakeArgs)" }
    if ($Targets) { $cmd += " --targets-b64 $(ConvertTo-B64 $Targets)" }
    if ($NoBuild) { $cmd += ' --no-build' }
    if ($VerboseBuild) { $cmd += ' --verbose' }
    return (Invoke-Remote $Name $cmd)
}
