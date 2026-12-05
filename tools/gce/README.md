# yafu on Google Compute Engine

Scripts that create a yafu dev VM in about two minutes and delete it when
you're done, so nothing is left running or billing.

- **Base image, built once:** Ubuntu 24.04 with gcc 13/14, clang, GMP
  (x86-64 "fat" build, so it runs at full speed on any x86 CPU) and GMP-ECM,
  installed in `/usr/local`. There is one image for x86-64 and one for arm64.
  Storage costs a few cents a month.
- **Per-VM build:** each VM builds yafu itself with `USE_NATIVE=1`, so the
  binary matches whatever CPU you got. That takes a minute or two.
- **Source:** the VM gets your local working tree, uncommitted edits
  included, or a clone of a GitHub branch.

| Script | What it does |
|---|---|
| `gce-image.ps1` | Builds the base image. Run once per architecture, then whenever you want newer GMP, ECM or compilers. |
| `gce-up.ps1` | Creates or restarts a VM, sends the source, builds yafu, and adds `Host <name>` to `~/.ssh/config`. |
| `gce-sync.ps1` | Sends your current working tree to the VM and rebuilds incrementally. |
| `gce-down.ps1` | Copies results back to `tools\gce\results\`, then deletes the VM and its disk. |
| `gce-list.ps1` | Shows which VMs and images exist, i.e. what is costing money. |

Settings such as zones, default ISA and cores, make args, safety limits and
GMP/ECM versions live in [gce-config.ps1](gce-config.ps1).

## Before you use this

- **Windows only, for now.** The scripts you run locally are PowerShell
  (Windows PowerShell 5.1 or PowerShell 7) and use the Windows OpenSSH
  client. The scripts that run on the VMs (`remote/*.sh`) are plain bash.
- **Charges.** VMs, disks and images are billed to your Google Cloud
  project. The safety nets below limit what a forgotten VM can cost, but
  check `gce-list.ps1` when you're done.
- **Firewall.** `gce-image.ps1` adds a rule, `yafu-allow-ssh`, to the
  project's `default` network. It allows ssh (tcp:22) from any address, but
  only to VMs tagged `yafu`. That matches Google's own default ssh rule, and
  the VMs accept key logins only. To restrict it to your own address:
  `gcloud compute firewall-rules update yafu-allow-ssh --source-ranges=<your-ip>/32`
- **OS Login is turned off on these VMs.** Login uses a dedicated key,
  `~/.ssh/yafu_gce`, for user `yafu`, passed in instance metadata. If your
  Google Cloud organization enforces OS Login by policy, the VMs will refuse
  this key, so use a personal project.
- **Your `~/.ssh/config` is edited.** `gce-up.ps1` adds one `Host <name>`
  block per VM, between `# BEGIN yafu-gce <name>` and `# END yafu-gce <name>`
  lines, and `gce-down.ps1` removes it. Nothing else in the file is changed.
- **Zones.** The default zone list is US central and east. Edit `Zones` in
  [gce-config.ps1](gce-config.ps1) or pass `-Zone <region>` to use others.

## One-time setup

1. Allow local PowerShell scripts to run, if you haven't already. These
   scripts need it, and so does the `gcloud` command in PowerShell (without
   it you get "running scripts is disabled on this system"):
   ```powershell
   Set-ExecutionPolicy -Scope CurrentUser RemoteSigned
   ```
2. Install the Google Cloud CLI, open a **new** terminal, and log in. The
   `gcloud init` step also picks your project.
   ```powershell
   winget install Google.CloudSDK
   ```
   ```powershell
   gcloud init
   ```
3. Build the images. This takes about 20–30 minutes each and you don't need
   to watch it. The first run also enables the Compute API and adds an ssh
   firewall rule for VMs tagged `yafu`.
   ```powershell
   .\tools\gce\gce-image.ps1 -Arch both
   ```

New projects have small CPU quotas per region and per family (for example
`C3D_CPUS`) and a separate quota for spot VMs. If a create call fails with a
quota error in every zone, request more quota under IAM & Admin → Quotas.

## Everyday use

```powershell
.\tools\gce\gce-up.ps1 -Isa zen4 -Cores 4    # ~2 min: VM up, yafu built from your working tree
ssh yafu-zen4                                # yafu is in ~/yafu
# ...edit locally...
.\tools\gce\gce-sync.ps1                     # push edits, incremental rebuild
.\tools\gce\gce-down.ps1                     # fetch factor.log, delete VM + disk
```

VS Code Remote-SSH also works with the `yafu-zen4` host.

### Choosing hardware

`.\tools\gce\gce-up.ps1 -ListIsa` prints the table:

| -Isa | Family | CPU |
|---|---|---|
| `zen5` | c4d | AMD Turin: AVX-512 + IFMA, full width |
| `zen4` (`avx512`, `ifma`) | c3d | AMD Genoa: AVX-512 + IFMA |
| `zen3` (`avx2`) | t2d | AMD Milan: AVX2 only |
| `emr` | c4 | Intel Emerald Rapids |
| `spr` | c3 | Intel Sapphire Rapids |
| `icelake` | n2 + min CPU platform | Intel Ice Lake: AVX-512 + IFMA |
| `cascadelake` | c2 | Intel Cascade Lake: AVX-512, no IFMA |
| `axion` (`arm`, `sve2`) | c4a | Google Axion, Neoverse V2: SVE2 |
| `altra` (`neon`) | t2a | Ampere Altra, Neoverse N1: NEON only |

- `-Cores N` gets the smallest size in that family with at least N vCPUs.
  The smallest sizes are 4 vCPUs for c3/c3d/c2, and 1–2 for most others.
  `-Shape highcpu|highmem` changes the memory per vCPU.
- `-MachineType n2d-standard-2` names an exact machine type, for anything not
  in the table.
- `-Zone us-east1` or `-Zone us-east4-b,us-east1-c` replaces the configured
  zone list. By default the scripts try us-central1 (Iowa), then us-east5
  (Ohio), us-east4, and us-east1, and use the first zone that has the
  machine and capacity.
- `-Spot` is typically 60–90% cheaper, but GCE can reclaim the VM at any
  time, so copy results off promptly.
- `-Name` lets several VMs run at once. The default name is `yafu-<isa>`,
  so `-Isa zen4` and `-Isa axion` already coexist.

### Testing a lower ISA on a bigger CPU

The build adds `USE_NATIVE=1` unless your make arguments name an ISA flag.
To exercise the AVX2 code paths on a Zen 4 VM:

```powershell
.\tools\gce\gce-sync.ps1 -MakeArgs 'ECM=1 USE_AVX2=1'
```

When the make arguments change, the build runs `make clean` first. Other
examples are `-MakeArgs 'ECM=1 CC=clang'`, `-MakeArgs 'ECM=1 CC=gcc-14'`, and
`-Targets 'yafu lasieve'`. For several ISA builds side by side, run
`tools/build_matrix.sh` on the VM with `GMP_PREFIX=/usr/local ECM_PREFIX=/usr/local`.

### Building from GitHub instead of your working tree

```powershell
.\tools\gce\gce-up.ps1 -Source git -Branch master
```

## Safety nets against a forgotten VM

- **MaxHours** (default 24) is passed to GCE as `--max-run-duration`. GCE
  deletes the VM after that many hours even if your PC is off.
  `-MaxHours 0` disables it.
- **IdleMinutes** (default 90): the VM powers itself off after this long
  with no ssh connection and a quiet CPU. Long unattended runs keep the load
  up, so they don't count as idle. A stopped VM bills only for its disk,
  about $3/month for 30 GB. `gce-up.ps1` restarts it; `gce-down.ps1` deletes it.
- `.\tools\gce\gce-list.ps1` shows everything that still exists.

## How it fits together

- `remote/image-setup.sh` runs on a temporary builder VM to make the image.
  `gce-image.ps1` follows its progress on the serial console.
- `remote/instance-startup.sh` runs at every boot of a dev VM. It sets up
  the idle watchdog and lets the dev user run `perf` without sudo.
- `remote/build-yafu.sh` is copied over on every sync. It unpacks the
  snapshot (using rsync `--checksum`, so only changed files get new mtimes),
  removes files you deleted locally, and runs make. The make log is
  `~/yafu-build.log`; pass `-VerboseBuild` to stream it instead.
- `gce-sync.ps1` snapshots your working tree through a temporary git index.
  Your real index is never touched, line endings arrive as LF, and untracked
  files matching `SyncUntrackedPattern` (source-like extensions) go along
  too; `-AllUntracked` sends every untracked, non-ignored file.
- Login is a dedicated key, `~/.ssh/yafu_gce`, created on first use, for
  user `yafu`. It is passed in instance metadata, and OS Login is turned off
  for these VMs.
