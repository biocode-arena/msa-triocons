import sys
rows=[]
for line in open(sys.argv[1]):
    line=line.strip()
    if line.startswith('>'): rows.append([line,''])
    elif line and rows: rows[-1][1]+=''.join(c.upper() for c in line if c not in '-~.+#' and not c.isspace())
n=max(len(s) for _,s in rows)
with open(sys.argv[2],'w') as f:
    for name,s in rows: f.write(name+'\n'+s.ljust(n,'-')+'\n')
