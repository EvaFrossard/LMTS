import argparse
import re
import time

import serial
import serial.tools.list_ports


BAUD_CANDIDATES = [9600, 19200, 38400, 57600, 115200, 230400, 460800, 921600, 2000000]
POLL_COMMANDS = [b"R\r", b"R\n", b"R\r\n", b"RD\r", b"?\r"]
NUM_RE = re.compile(r"[+-]?\d+\.?\d*(?:[eE][+-]?\d+)?")


def list_ports() -> None:
    print("Available COM ports:")
    for p in serial.tools.list_ports.comports():
        print(f"  {p.device}: {p.description}")


def parse_numeric(text: str):
    match = NUM_RE.search(text.replace(",", "."))
    if not match:
        return None
    try:
        return float(match.group())
    except ValueError:
        return None


def passive_read(ser: serial.Serial, n_reads: int = 10, read_timeout: float = 0.4) -> int:
    hits = 0
    for i in range(n_reads):
        end = time.time() + read_timeout
        got = b""
        while time.time() < end:
            if ser.in_waiting:
                got = ser.readline()
                break
            time.sleep(0.02)

        if got:
            txt = got.decode(errors="replace").strip()
            num = parse_numeric(txt)
            suffix = f" | parsed={num}" if num is not None else ""
            print(f"    [P{i:02d}] {repr(got[:60])} -> '{txt}'{suffix}")
            hits += 1
        else:
            print(f"    [P{i:02d}] <timeout>")
    return hits


def poll_read(ser: serial.Serial, commands, lines_per_cmd: int = 3) -> int:
    hits = 0
    for cmd in commands:
        print(f"    Sending {cmd!r}")
        ser.reset_input_buffer()
        ser.write(cmd)
        ser.flush()
        time.sleep(0.15)

        for j in range(lines_per_cmd):
            raw = ser.readline()
            if raw:
                txt = raw.decode(errors="replace").strip()
                num = parse_numeric(txt)
                suffix = f" | parsed={num}" if num is not None else ""
                print(f"      [Q{j:02d}] {repr(raw[:60])} -> '{txt}'{suffix}")
                hits += 1
            else:
                print(f"      [Q{j:02d}] <timeout>")
    return hits


def probe_baud(port: str, baud: int, timeout: float) -> int:
    print(f"\n=== Testing {port} @ {baud} ===")
    try:
        ser = serial.Serial(
            port=port,
            baudrate=baud,
            timeout=timeout,
            bytesize=serial.EIGHTBITS,
            parity=serial.PARITY_NONE,
            stopbits=serial.STOPBITS_ONE,
            xonxoff=False,
            rtscts=False,
            dsrdtr=False,
        )
    except serial.SerialException as e:
        print(f"  Open failed: {e}")
        return 0

    try:
        try:
            ser.setDTR(True)
            ser.setRTS(True)
        except Exception:
            pass

        ser.reset_input_buffer()
        ser.reset_output_buffer()
        time.sleep(0.3)

        print("  Passive stream check:")
        passive_hits = passive_read(ser, n_reads=8, read_timeout=min(0.6, timeout))

        print("  Poll command check:")
        poll_hits = poll_read(ser, POLL_COMMANDS, lines_per_cmd=2)

        total_hits = passive_hits + poll_hits
        print(f"  Result: {total_hits} response lines")
        return total_hits
    finally:
        ser.close()


def main() -> None:
    parser = argparse.ArgumentParser(description="Futek serial diagnostic")
    parser.add_argument("--port", default="COM6", help="Serial port, e.g. COM6")
    parser.add_argument("--baud", type=int, default=None, help="Single baud to test")
    parser.add_argument("--timeout", type=float, default=1.0, help="Read timeout (s)")
    args = parser.parse_args()

    list_ports()

    bauds = [args.baud] if args.baud else BAUD_CANDIDATES
    best = (None, 0)

    for baud in bauds:
        hits = probe_baud(args.port, baud, args.timeout)
        if hits > best[1]:
            best = (baud, hits)

    print("\n=== Summary ===")
    if best[1] > 0:
        print(f"Best candidate: {args.port} @ {best[0]} with {best[1]} response lines")
        print("Use this baud in your notebook/script for the next measurement run.")
    else:
        print("No responses detected on tested settings.")
        print("Check wiring/power, COM port selection, and whether the device requires a specific protocol command.")


if __name__ == "__main__":
    main()
