#!/usr/bin/env python3
"""Patch RUNPATH of ELF shared libraries to $ORIGIN."""
import struct
import sys
import os
import glob


def patch_rpath(filepath, new_rpath="$ORIGIN"):
    with open(filepath, "rb") as f:
        data = bytearray(f.read())

    if data[:4] != b"\x7fELF":
        return False

    is_64 = data[4] == 2
    is_le = data[5] == 1
    fmt_q = "<Q" if is_le else ">Q"
    fmt_I = "<I" if is_le else ">I"
    fmt_H = "<H" if is_le else ">H"
    ptr_size = 8 if is_64 else 4

    e_phoff = struct.unpack_from(fmt_q if is_64 else fmt_I, data, 32 if is_64 else 28)[0]
    e_phentsize = struct.unpack_from(fmt_H, data, 54 if is_64 else 42)[0]
    e_phnum = struct.unpack_from(fmt_H, data, 56 if is_64 else 44)[0]

    for i in range(e_phnum):
        off = e_phoff + i * e_phentsize
        p_type = struct.unpack_from(fmt_I, data, off)[0]
        if p_type != 2:  # PT_DYNAMIC
            continue

        p_offset = struct.unpack_from(fmt_q if is_64 else fmt_I, data, off + ptr_size)[0]
        p_filesz = struct.unpack_from(fmt_q if is_64 else fmt_I, data, off + 2 * ptr_size + ptr_size)[0]

        dyn_off = p_offset
        dyn_end = p_offset + p_filesz
        strtab = None
        rpath_off = None

        while dyn_off < dyn_end:
            d_tag = struct.unpack_from(fmt_q if is_64 else fmt_I, data, dyn_off)[0]
            d_val = struct.unpack_from(fmt_q if is_64 else fmt_I, data, dyn_off + ptr_size)[0]

            if d_tag == 5:  # DT_STRTAB
                strtab = d_val
            elif d_tag in (15, 29):  # DT_RPATH / DT_RUNPATH
                rpath_off = dyn_off + ptr_size
            elif d_tag == 0:  # DT_NULL
                break

            dyn_off += 2 * ptr_size

        if rpath_off is not None and strtab is not None:
            old_off = struct.unpack_from(fmt_q if is_64 else fmt_I, data, rpath_off)[0]
            idx = strtab + old_off
            old = b""
            while idx < len(data) and data[idx] != 0:
                old += bytes([data[idx]])
                idx += 1

            if old == new_rpath.encode():
                return False

            new_bytes = new_rpath.encode() + b"\x00"
            padded = new_bytes.ljust(len(old) + 1, b"\x00")
            data[strtab + old_off : strtab + old_off + len(padded)] = padded

            with open(filepath, "wb") as f:
                f.write(data)
            return True

    return False


if len(sys.argv) < 2:
    print(f"Usage: {sys.argv[0]} <lib_dir>")
    sys.exit(1)

lib_dir = sys.argv[1]
patched = 0
for lib in glob.glob(os.path.join(lib_dir, "lib*.so*")):
    if os.path.islink(lib):
        continue
    try:
        if patch_rpath(lib):
            patched += 1
            print(f"  patched: {os.path.basename(lib)}")
    except Exception as e:
        print(f"  error: {os.path.basename(lib)} - {e}")

print(f"Patched {patched} libraries in {lib_dir}")
