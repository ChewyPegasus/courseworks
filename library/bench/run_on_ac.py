"""Run one benchmark stage on mains power only.

Usage: python run_on_ac.py <output file> <command> [args...]

On battery Windows lowers the processor's clock (the timings grow 2-3 times),
and an idle laptop may go to sleep in the middle of a measurement. The stage
is therefore run with the system kept awake (SetThreadExecutionState), the
power source is polled every few seconds, and if the machine switches to
battery the stage is stopped. The output is written to <output>.part and
renamed to <output> only when the stage finished on mains power, so an
interrupted stage never replaces a complete result.
Exit code: 3 if the machine is (or switched to) on battery - the stage can be
repeated on mains power; otherwise that of the command.
"""
import ctypes
import os
import shutil
import subprocess
import sys
import time

ON_BATTERY = 3

ES_CONTINUOUS = 0x80000000
ES_SYSTEM_REQUIRED = 0x00000001
POLL_S = 5


class SYSTEM_POWER_STATUS(ctypes.Structure):
    _fields_ = [("ACLineStatus", ctypes.c_ubyte), ("BatteryFlag", ctypes.c_ubyte),
                ("BatteryLifePercent", ctypes.c_ubyte), ("SystemStatusFlag", ctypes.c_ubyte),
                ("BatteryLifeTime", ctypes.c_ulong), ("BatteryFullLifeTime", ctypes.c_ulong)]


def on_battery():
    if sys.platform != "win32":
        return False
    status = SYSTEM_POWER_STATUS()
    if not ctypes.windll.kernel32.GetSystemPowerStatus(ctypes.byref(status)):
        return False
    return status.ACLineStatus == 0


def main():
    if len(sys.argv) < 3:
        print(__doc__, file=sys.stderr)
        return 2
    out, cmd = sys.argv[1], sys.argv[2:]
    # CreateProcess does not resolve a relative path like build/bench_groebner.exe
    exe = os.path.abspath(cmd[0]) if os.path.exists(cmd[0]) else shutil.which(cmd[0])
    if exe is None:
        print(f"run_on_ac: command not found: {cmd[0]}", file=sys.stderr)
        return 2
    cmd = [exe] + cmd[1:]
    if on_battery():
        print("run_on_ac: running on battery, connect the charger before benchmarking", file=sys.stderr)
        return ON_BATTERY
    if sys.platform == "win32":
        ctypes.windll.kernel32.SetThreadExecutionState(ES_CONTINUOUS | ES_SYSTEM_REQUIRED)
    part = out + ".part"
    with open(part, "w", newline="") as f:
        proc = subprocess.Popen(cmd, stdout=f)
        while proc.poll() is None:
            time.sleep(POLL_S)
            if on_battery():
                proc.kill()
                proc.wait()
                print(f"run_on_ac: switched to battery, stage stopped; partial output in {part}", file=sys.stderr)
                return ON_BATTERY
    if proc.returncode != 0:
        print(f"run_on_ac: command failed with code {proc.returncode}; output in {part}", file=sys.stderr)
        return proc.returncode
    os.replace(part, out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
