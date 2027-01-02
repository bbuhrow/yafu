# gce-config.ps1 -- settings for the gce-*.ps1 scripts.  Edit to taste.
# Every value here is a default; most can be overridden per run with a
# parameter of the same name (see the README).

$GceConfig = @{
    # GCP project.  Empty = whatever `gcloud config get-value project` says.
    Project      = ''

    # Zones to try, in order.  The first zone that offers the machine type and
    # has capacity wins.  us-central1 = Iowa, us-east5 = Columbus OH,
    # us-east4 = N. Virginia, us-east1 = S. Carolina.
    Zones        = @(
        'us-central1-a', 'us-central1-b', 'us-central1-c', 'us-central1-f',
        'us-east5-a', 'us-east5-b', 'us-east5-c',
        'us-east4-a', 'us-east4-b', 'us-east4-c',
        'us-east1-b', 'us-east1-c', 'us-east1-d'
    )

    DefaultIsa   = 'zen4'
    DefaultCores = 4            # rounded up to the nearest size the family offers
    DefaultShape = 'standard'   # standard | highcpu | highmem
    DiskGb       = 30

    # Safety nets against a forgotten VM:
    MaxHours     = 24   # GCE deletes the VM this long after it starts (0 = no limit)
    IdleMinutes  = 90   # VM powers off after this long with no ssh and low load (0 = never)

    # Where the instance gets yafu from:
    #   local = your working tree here, uncommitted edits included (gce-sync.ps1)
    #   git   = a clone of RepoUrl / Branch
    Source       = 'local'
    RepoUrl      = 'https://github.com/bbuhrow/yafu.git'
    Branch       = 'master'

    # Extra make arguments and targets.  With no USE_* ISA flag in MakeArgs,
    # the build adds USE_NATIVE=1 for whatever CPU the VM landed on.
    MakeArgs     = 'ECM=1'
    Targets      = 'yafu'

    # Untracked files gce-sync.ps1 sends along (tracked files always go).
    SyncUntrackedPattern = '\.(c|h|cc|cpp|hpp|cu|cuh|cl|s|asm|inc|mk|py|sh|ini)$'
    # Tracked files gce-sync.ps1 leaves out (they would cost ~90 MB per sync):
    # Windows binaries, VS projects, papers, test outputs, and the prebuilt
    # x86 lasieve sievers.  For NFS, build the sievers on the VM for its own
    # CPU instead: -Targets 'yafu lasieve', then run yafu with
    # -ggnfs_dir factor/lasieve5_64/ (or set ggnfs_dir in yafu.ini).
    SyncExcludePattern   = '^(bin|dll|build\.vc22|test_bayes_[^/]*)/|\.(exe|dll|lib|pdb|pdf|zip|xlsx|vcxproj|filters|sln|props)$|^arith/vecpoly/vp_test$|gnfs-lasieve4I\d+e$'

    # Files gce-down.ps1 copies back before deleting (relative to ~/yafu on
    # the VM, globs allowed), into tools\gce\results\<name>-<time>\.
    FetchFiles   = @('factor.log')

    # Image contents (gce-image.ps1).  ECM tags look like git-7.0.6.
    GmpVersion   = '6.3.0'
    EcmTag       = 'git-7.0.6'
    ImagePrefix  = 'yafu-env'
    BaseImageX86 = 'ubuntu-2404-lts-amd64'
    BaseImageArm = 'ubuntu-2404-lts-arm64'
    BuilderX86   = 'n2d-standard-8'
    BuilderArm   = 'c4a-standard-8'

    SshUser      = 'yafu'
    SshKey       = (Join-Path $HOME '.ssh\yafu_gce')
}

# -Isa name -> machine family.  `gce-up.ps1 -ListIsa` prints this table.
# MinCpu pins a CPU generation in families that mix them; DiskType is the
# boot disk the family needs (the newer families only take Hyperdisk).
$GceIsaTable = [ordered]@{
    zen5        = @{ Family = 'c4d'; Arch = 'x86_64'; DiskType = 'hyperdisk-balanced'
                     Desc = 'AMD Turin (Zen 5): AVX-512 + IFMA, full 512-bit datapath' }
    zen4        = @{ Family = 'c3d'; Arch = 'x86_64'
                     Desc = 'AMD Genoa (Zen 4): AVX-512 + IFMA, 256-bit datapath' }
    zen3        = @{ Family = 't2d'; Arch = 'x86_64'
                     Desc = 'AMD Milan (Zen 3): AVX2, no AVX-512; 1 vCPU = 1 core' }
    emr         = @{ Family = 'c4';  Arch = 'x86_64'; DiskType = 'hyperdisk-balanced'
                     Desc = 'Intel Emerald Rapids: AVX-512 + IFMA, AMX' }
    spr         = @{ Family = 'c3';  Arch = 'x86_64'
                     Desc = 'Intel Sapphire Rapids: AVX-512 + IFMA, AMX' }
    icelake     = @{ Family = 'n2';  Arch = 'x86_64'; MinCpu = 'Intel Ice Lake'
                     Desc = 'Intel Ice Lake: AVX-512 + IFMA' }
    cascadelake = @{ Family = 'c2';  Arch = 'x86_64'
                     Desc = 'Intel Cascade Lake: AVX-512, no IFMA' }
    axion       = @{ Family = 'c4a'; Arch = 'arm64'; DiskType = 'hyperdisk-balanced'
                     Desc = 'Google Axion (Neoverse V2): NEON + SVE2 (128-bit)' }
    altra       = @{ Family = 't2a'; Arch = 'arm64'
                     Desc = 'Ampere Altra (Neoverse N1): NEON, no SVE; 1 vCPU = 1 core' }
}

$GceIsaAlias = @{
    avx512 = 'zen4'; ifma = 'zen4'; avx2 = 'zen3'
    arm = 'axion'; arm64 = 'axion'; sve = 'axion'; sve2 = 'axion'; neon = 'altra'
}
