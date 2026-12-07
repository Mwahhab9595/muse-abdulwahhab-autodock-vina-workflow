#!/usr/bin/env python3
"""Fail the build when the app icon is not really inside the exe.

Usage:  python tools/check_icon.py                       # check the .ico alone
        python tools/check_icon.py <exe> [<exe> ...]     # and every exe given

A PyInstaller build can finish with a generic icon and still exit 0, so the
release pipeline runs this after the build. It reads the icon group out of the
exe resources and compares it with assets/avw.ico: the sizes have to match and
at least one image has to be present byte for byte, which a fallback icon
cannot satisfy.
"""
import struct
import sys

ICO = "assets/avw.ico"
NEED = [(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)]


def read_ico(path):
    d = open(path, "rb").read()
    reserved, kind, count = struct.unpack("<HHH", d[:6])
    if reserved or kind != 1:
        raise SystemExit("%s is not an ICO file" % path)
    out = []
    for i in range(count):
        w, h, colors, r, planes, bpp, size, off = struct.unpack("<BBBBHHII", d[6 + 16 * i:22 + 16 * i])
        data = d[off:off + size]
        out.append({"w": w or 256, "h": h or 256, "bpp": bpp,
                    "kind": "png" if data[:8] == b"\x89PNG\r\n\x1a\n" else "bmp",
                    "data": data})
    return out


def exe_icon_groups(path):
    """Every icon group in the exe's resources, as lists of (w, h, bytes)."""
    d = open(path, "rb").read()
    if d[:2] != b"MZ":
        raise SystemExit("%s is not a Windows exe" % path)
    pe = struct.unpack("<I", d[0x3c:0x40])[0]
    if d[pe:pe + 4] != b"PE\0\0":
        raise SystemExit("%s is not a Windows exe" % path)
    nsec = struct.unpack("<H", d[pe + 6:pe + 8])[0]
    optsz = struct.unpack("<H", d[pe + 20:pe + 22])[0]
    opt = pe + 24
    magic = struct.unpack("<H", d[opt:opt + 2])[0]
    ddoff = opt + (112 if magic == 0x20b else 96)
    rsrc_rva, rsrc_sz = struct.unpack("<II", d[ddoff + 16:ddoff + 24])
    if not rsrc_rva:
        return []
    so = opt + optsz
    base = None
    for i in range(nsec):
        s = d[so + 40 * i:so + 40 * i + 40]
        name = s[:8].rstrip(b"\0").decode("latin1")
        vsz, va, rsz, ra = struct.unpack("<IIII", s[8:24])
        if name == ".rsrc":
            base = ra
    if base is None:
        return []
    sec = d[base:base + rsrc_sz]
    groups = []
    for i in range(len(sec) - 6):
        if sec[i:i + 4] != b"\x00\x00\x01\x00":
            continue
        count = struct.unpack("<H", sec[i + 4:i + 6])[0]
        if not 1 <= count <= 16 or i + 6 + 14 * count > len(sec):
            continue
        rows, ok = [], True
        for k in range(count):
            w, h, col, res, planes, bpp, size, rid = struct.unpack("<BBBBHHIH", sec[i + 6 + 14 * k:i + 20 + 14 * k])
            if size > 500000 or rid == 0 or rid > 64:
                ok = False
                break
            rows.append((w or 256, h or 256, size))
        if ok:
            groups.append(rows)
    return groups


def main(argv):
    imgs = read_ico(ICO)
    have = {(x["w"], x["h"]) for x in imgs}
    missing = [s for s in NEED if s not in have]
    for x in imgs:
        print("  icon %dx%d %d bpp %s %d bytes" % (x["w"], x["h"], x["bpp"], x["kind"], len(x["data"])))
    if missing:
        raise SystemExit("%s is missing the sizes %s" % (ICO, missing))
    if not argv:
        print("%s has all 7 sizes" % ICO)
        return 0
    for exe in argv:
        groups = exe_icon_groups(exe)
        want = sorted((x["w"], x["h"]) for x in imgs)
        hit = [g for g in groups if sorted((w, h) for w, h, _ in g) == want]
        if not hit:
            raise SystemExit("%s carries icon sizes %s, expected %s - the build did not embed %s"
                             % (exe, [sorted((w, h) for w, h, _ in g) for g in groups], want, ICO))
        blob = open(exe, "rb").read()
        if not any(x["data"] in blob for x in imgs):
            raise SystemExit("%s has an icon group of the right sizes but none of the images from %s are inside it"
                             % (exe, ICO))
        print("%s: icon group %s, images present byte for byte" % (exe, want))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
