# research/reviews/opus_audit/hic_outside_note/code/hic_header_attrs.py
"""Print the attribute key/value pairs and normalization names stored in .hic v8/v9 headers (read-only).
Layout per repos/mariner_hi-c/lab/hic-file-auditor/header.md. Usage: python hic_header_attrs.py file.hic ..."""
import struct, sys

def cstr(f):
    b = bytearray()
    while True:
        c = f.read(1)
        if not c or c == b"\0":
            return b.decode(errors="replace")
        b += c

for path in sys.argv[1:]:
    with open(path, "rb") as f:
        magic = f.read(4); ver = struct.unpack("<i", f.read(4))[0]; master = struct.unpack("<q", f.read(8))[0]
        genome = cstr(f)
        if ver >= 9:
            nvi_pos, nvi_len = struct.unpack("<qq", f.read(16))
        nattr = struct.unpack("<i", f.read(4))[0]
        attrs = {}
        for _ in range(nattr):
            k = cstr(f); v = cstr(f); attrs[k] = v
        print(f"== {path}\n version {ver} genome {genome} nAttributes {nattr}")
        for k, v in attrs.items():
            print(f"  [{k}] {v[:3000]}")
        if ver >= 9:
            f.seek(nvi_pos)
            n = struct.unpack("<i", f.read(4))[0]
            types = set()
            for _ in range(n):
                t = cstr(f); chrIdx = struct.unpack("<i", f.read(4))[0]; unit = cstr(f)
                bs = struct.unpack("<i", f.read(4))[0]; pos = struct.unpack("<q", f.read(8))[0]; nb = struct.unpack("<q", f.read(8))[0]
                types.add((t, unit))
            print(f"  normalization vectors: {n} entries; types {sorted(types)}")
