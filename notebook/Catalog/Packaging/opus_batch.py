# research/notebook/Catalog/Packaging/opus_batch.py
"""Prepare the replacement and the detailed audit directly from the vault."""
import re
from package import root, out

failed = 'Review - Audit Contacts - Collection 02.md'
audit = sorted((root / 'notebook/Sources/07 - Detailed Opus Audit').rglob('*.md'))
assert len(audit) == 83
inputs = {failed: out[failed], **{p.name:p.read_bytes() for p in audit}}
assert len(inputs) == 84

# Keep path information as ordinary text so no HTML comment markers are needed.
marker = re.compile(rb'(?m)^<!-- ([^<>\r\n]+\.md) -->$')
batch = {}
for source, raw in inputs.items():
    clean = marker.sub(rb'Source file: \1', raw)
    assert b'<!--' not in clean, source
    assert re.sub(rb'(?m)^Source file: ([^\r\n]+\.md)$', rb'<!-- \1 -->', clean) == raw
    if source == failed:
        name = 'Hi-C Contacts - Loop Lineage, Panels and Verification.txt'
        prefix = b'Hi-C contacts audit\nLoop lineage, overlap panels and independent verification\n\n'
    else:
        name = source
        prefix = ('# ' + source[:-3] + '\n\n').encode()
    assert name not in batch and name not in out
    batch[name] = prefix + clean
    batch[name].decode('utf-8')
