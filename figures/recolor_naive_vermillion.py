"""Swap the existing 'naive' rose (#C56B78) fill/stroke
color for a muted, colorblind-safe red-orange (Okabe-Ito vermillion, #D55E00)
across the already-vector figures that use it, without touching geometry,
text, or any plotted values. Pure content-stream color substitution.
"""
import re
import fitz

OLD_RGB = (197, 107, 120)   # #C56B78 "naive" rose
NEW_RGB = (213, 94, 0)      # #D55E00 Okabe-Ito vermillion

def norm(rgb):
    return tuple(c / 255.0 for c in rgb)

OLD = norm(OLD_RGB)
NEW = norm(NEW_RGB)

# matplotlib's pdf backend emits "r g b rg" (fill) / "r g b RG" (stroke) with
# ~10 significant decimal digits; match with tolerance on the numeric tokens.
NUM = r"[01]\.\d{6,12}"
PATTERN = re.compile(
    rf"({NUM})\s+({NUM})\s+({NUM})\s+(rg|RG)"
)

def close(a, b, tol=1e-6):
    return abs(a - b) < tol

def recolor(path):
    doc = fitz.open(path)
    changed = 0
    for page in doc:
        for xref in page.get_contents():
            stream = doc.xref_stream(xref).decode("latin1")

            def repl(m):
                nonlocal changed
                r, g, b = float(m.group(1)), float(m.group(2)), float(m.group(3))
                op = m.group(4)
                if close(r, OLD[0]) and close(g, OLD[1]) and close(b, OLD[2]):
                    changed += 1
                    return f"{NEW[0]:.10f} {NEW[1]:.10f} {NEW[2]:.10f} {op}"
                return m.group(0)

            new_stream = PATTERN.sub(repl, stream)
            if new_stream != stream:
                doc.update_stream(xref, new_stream.encode("latin1"))
    if changed:
        import os
        tmp = path + ".tmp"
        doc.save(tmp)
        doc.close()
        os.replace(tmp, path)
    else:
        doc.close()
    return changed

if __name__ == "__main__":
    import sys
    for f in sys.argv[1:]:
        n = recolor(f)
        print(f"{f}: {n} color tokens recolored")
