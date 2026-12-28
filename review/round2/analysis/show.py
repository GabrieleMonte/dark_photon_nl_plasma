import re, sys
txt = open(sys.argv[1]).read()
keep = []
skip_block = False
for line in txt.splitlines():
    s = line.strip()
    if re.match(r'^(ax\d*\w*\.|fig\d*|plt\.|gs\d*|pl\.savefig|handles|for ax in)', s):
        continue
    keep.append(line)
print('\n'.join(keep))
