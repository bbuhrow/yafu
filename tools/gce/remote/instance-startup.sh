#!/bin/bash
# instance-startup.sh -- startup-script for yafu dev instances (runs as root
# on every boot).  Machine-level setup only; the yafu build itself is driven
# over ssh by gce-up.ps1 / gce-sync.ps1.

md() { curl -sf -H 'Metadata-Flavor: Google' \
         "http://metadata.google.internal/computeMetadata/v1/instance/attributes/$1"; }

# let the dev user run perf without sudo
sysctl -q -w kernel.perf_event_paranoid=1 || true

# idle watchdog: power off after N minutes with no ssh connections and a quiet
# CPU.  A stopped VM costs only its disk; gce-up.ps1 restarts it,
# gce-down.ps1 deletes it.  Long unattended runs keep the load up, so they are
# not counted as idle.
IDLE=$(md yafu-idle-minutes || true)
if [[ "$IDLE" =~ ^[0-9]+$ ]] && (( IDLE > 0 )); then
    cat > /usr/local/sbin/yafu-idle-watchdog <<'EOF'
#!/bin/bash
limit=$1
idle=0
while sleep 60; do
    conns=$(ss -Htn state established '( sport = :22 )' | wc -l)
    busy=$(awk '{ print ($2 > 0.30) }' /proc/loadavg)
    if (( conns == 0 && busy == 0 )); then idle=$((idle + 1)); else idle=0; fi
    if (( idle >= limit )); then
        logger -t yafu-idle "idle for $limit minutes: powering off"
        shutdown -h now
        exit 0
    fi
done
EOF
    chmod 755 /usr/local/sbin/yafu-idle-watchdog
    systemctl stop yafu-idle-watchdog > /dev/null 2>&1 || true
    systemctl reset-failed yafu-idle-watchdog > /dev/null 2>&1 || true
    systemd-run --unit=yafu-idle-watchdog /usr/local/sbin/yafu-idle-watchdog "$IDLE"
fi
