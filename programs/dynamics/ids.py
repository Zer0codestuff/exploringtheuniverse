"""Guard against rounded Gaia IDs: chk(frame) stops when source_id is not an exact int64 (a float keeps only 53 bits)."""
def chk(d, c="source_id"):
    assert str(d[c].dtype) == "int64", f"{c} is {d[c].dtype}, IDs may be rounded"
    return d
