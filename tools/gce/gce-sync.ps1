<#
.SYNOPSIS
Push your local yafu working tree to a GCE VM and rebuild yafu there.

.DESCRIPTION
Sends every tracked file as it is in your working tree (uncommitted edits
included, deletions honored) plus untracked source files, with LF line
endings.  Your git index and working tree are not touched: the snapshot is
made with a temporary index.  On the VM only files whose content changed are
updated, so make rebuilds only what changed.

.EXAMPLE
.\gce-sync.ps1                               # the only VM, default make args
.\gce-sync.ps1 -Name yafu-axion
.\gce-sync.ps1 -MakeArgs 'ECM=1 USE_AVX2=1'  # different ISA build (tree is cleaned)
.\gce-sync.ps1 -NoBuild
#>
[CmdletBinding()]
param(
    [string]$Name,
    [string]$MakeArgs,
    [string]$Targets,
    [switch]$NoBuild,
    [switch]$VerboseBuild,
    # Send all untracked, non-ignored files, not just source-like ones.
    [switch]$AllUntracked
)

$ErrorActionPreference = 'Stop'
. (Join-Path $PSScriptRoot 'gce-common.ps1')

if (-not $PSBoundParameters.ContainsKey('MakeArgs')) { $MakeArgs = $GceConfig.MakeArgs }
if (-not $Targets) { $Targets = $GceConfig.Targets }

# Snapshot the working tree into a tarball without touching the real index.
function New-SourceTarball([switch]$AllUntracked) {
    $ErrorActionPreference = 'Continue'
    $repo = (& git -C $PSScriptRoot rev-parse --show-toplevel)
    if ($LASTEXITCODE -ne 0) { throw 'Not inside a git checkout.' }
    $repo = $repo.Trim()
    $idxSrc = (& git -C $repo rev-parse --git-path index).Trim()
    if (-not [IO.Path]::IsPathRooted($idxSrc)) { $idxSrc = Join-Path $repo $idxSrc }

    $tmp = New-TempDir
    $idx = Join-Path $tmp 'index'
    Copy-Item $idxSrc $idx
    $saved = $env:GIT_INDEX_FILE
    try {
        $env:GIT_INDEX_FILE = $idx
        # 'add' stores LF content (core.autocrlf) and picks up edits and deletions
        & git -C $repo -c core.safecrlf=false add -u 2>$null
        if ($LASTEXITCODE -ne 0) { throw 'git add -u failed.' }
        $untracked = @(& git -C $repo -c core.quotepath=off ls-files -o --exclude-standard)
        if (-not $AllUntracked) {
            $untracked = @($untracked | Where-Object { $_ -match $GceConfig.SyncUntrackedPattern })
        }
        if ($untracked.Count -gt 0) {
            $list = Join-Path $tmp 'untracked.txt'
            Write-Utf8NoBom $list (($untracked -join "`n") + "`n")
            & git --literal-pathspecs -C $repo -c core.safecrlf=false add --pathspec-from-file=$list 2>$null
            if ($LASTEXITCODE -ne 0) { throw 'git add of untracked files failed.' }
        }
        if ($GceConfig.SyncExcludePattern) {
            $drop = @(& git -C $repo -c core.quotepath=off ls-files | Where-Object { $_ -match $GceConfig.SyncExcludePattern })
            if ($drop.Count -gt 0) {
                $list = Join-Path $tmp 'excluded.txt'
                Write-Utf8NoBom $list (($drop -join "`n") + "`n")
                & git --literal-pathspecs -C $repo rm -q --cached --pathspec-from-file=$list 2>$null
                if ($LASTEXITCODE -ne 0) { throw 'git rm --cached of excluded files failed.' }
            }
        }
        $tree = (& git -C $repo write-tree)
        if ($LASTEXITCODE -ne 0) { throw 'git write-tree failed.' }
    } finally {
        $env:GIT_INDEX_FILE = $saved
    }
    $out = Join-Path $tmp 'yafu-sync.tar.gz'
    # autocrlf off: archive the stored (LF) content as-is
    & git -C $repo -c core.autocrlf=false archive --format=tar.gz -o $out $tree.Trim()
    if ($LASTEXITCODE -ne 0) { throw 'git archive failed.' }
    return [pscustomobject]@{ Path = $out; Dir = $tmp; Untracked = $untracked }
}

Assert-Prereqs
$project = Get-GceProject
$inst = Resolve-Instance -Name $Name -Project $project
if ($inst.Status -ne 'RUNNING') {
    throw "$($inst.Name) is $($inst.Status); start it with: $PSScriptRoot\gce-up.ps1 -Name $($inst.Name)"
}
Set-SshHostBlock $inst.Name $inst.Ip

$snap = New-SourceTarball -AllUntracked:$AllUntracked
try {
    $mb = [math]::Round((Get-Item $snap.Path).Length / 1MB, 1)
    $note = ''
    if ($snap.Untracked.Count) { $note = ", incl. $($snap.Untracked.Count) untracked: $(($snap.Untracked | Select-Object -First 5) -join ' ')" }
    if ($snap.Untracked.Count -gt 5) { $note += ' ...' }
    Write-Step "Sending working tree to $($inst.Name) ($mb MB$note)"
    Copy-ToRemote $inst.Name @($snap.Path, (Join-Path $RemoteDir 'build-yafu.sh'))
} finally {
    Remove-Item -Recurse -Force $snap.Dir -ErrorAction SilentlyContinue
}

if (-not $NoBuild) { Write-Step "Building on $($inst.Name)" }
$code = Invoke-RemoteBuild -Name $inst.Name -Source local -MakeArgs $MakeArgs -Targets $Targets `
    -NoBuild:$NoBuild -VerboseBuild:$VerboseBuild
if ($code -ne 0) { throw "Remote build failed (exit $code). Details: ssh $($inst.Name) less yafu-build.log" }
