"""Refuse to benchmark on battery power.

On battery Windows lowers the processor's clock (and much more with the
battery saver), so the timings become several times larger and are not
comparable with runs on mains power. Exit code 1 if the machine runs on
battery; elsewhere (no battery information) it does nothing.
"""
import ctypes
import sys


class SYSTEM_POWER_STATUS(ctypes.Structure):
    _fields_ = [("ACLineStatus", ctypes.c_ubyte), ("BatteryFlag", ctypes.c_ubyte),
                ("BatteryLifePercent", ctypes.c_ubyte), ("SystemStatusFlag", ctypes.c_ubyte),
                ("BatteryLifeTime", ctypes.c_ulong), ("BatteryFullLifeTime", ctypes.c_ulong)]


def main():
    if sys.platform != "win32":
        return 0
    status = SYSTEM_POWER_STATUS()
    if not ctypes.windll.kernel32.GetSystemPowerStatus(ctypes.byref(status)):
        return 0
    if status.ACLineStatus == 0:
        print("check_power: running on battery, connect the charger before benchmarking", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
