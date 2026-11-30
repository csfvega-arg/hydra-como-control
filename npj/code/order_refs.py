"""Reorder \\bibitem entries of a .tex file by order of first citation (Nature style)."""
import re
import sys

path = sys.argv[1]
s = open(path).read()
b0 = s.index('\\begin{thebibliography}')
b0 = s.index('\n', b0) + 1
b1 = s.index('\\end{thebibliography}')
body, bib = s[:b0], s[b0:b1]
# split entries, keeping preceding comment lines with their entry
chunks = re.split(r'(?m)^(?=(?:%[^\n]*\n)*\\bibitem\{)', bib)
entries = {}
for c in chunks:
    m = re.search(r'\\bibitem\{([^}]+)\}', c)
    if m:
        entries[m.group(1)] = c.rstrip() + '\n\n'
order = []
for m in re.finditer(r'\\cite[np]?\{([^}]+)\}', body):
    for key in m.group(1).split(','):
        key = key.strip()
        if key not in order:
            order.append(key)
missing = [k for k in order if k not in entries]
unused = [k for k in entries if k not in order]
if missing:
    sys.exit(f'cited but not in bibliography: {missing}')
new = ''.join(entries[k] for k in order)
open(path, 'w').write(s[:b0] + '\n' + new + s[b1:])
print('ordered', len(order), 'references; unused (dropped):', unused)
