import re,sys
for f in sys.argv[1:]:
    t=open(f).read()
    hdr=re.search(r'=== CONE (b\d+)',t)
    if not hdr: print(f,'no header'); continue
    print('##',hdr.group(1), re.search(r'cone components: (\d+)',t).group(1) if 'cone components' in t else 'RUNNING')
    labs=re.findall(r'<\[ ([-\d, ]+) \], (\d+)>', t.split('nonzero beta')[0])
    nz={}
    for g,k in labs: nz.setdefault(g.replace(' ',''),0); nz[g.replace(' ','')]+=1
    for m in re.finditer(r'COMP dim (\d+)\s+vanishing classes \[(.*?)\]\s+gens \[(.*?)\]',t,re.S):
        dim,van,gens=m.groups()
        v=[x.replace(' ','') for x in re.findall(r'<\[ ([-\d, ]+) \], \d+>',van)]
        live={g:nz[g]-v.count(g) for g in nz if g!='0,0,0,0'}
        sup=[g for g,c in live.items() if c>0]
        ng=len([x for x in gens.split(',\n') if x.strip()])
        print('  dim',dim,'w0 vanish',v.count('0,0,0,0'),'support',sup,'(partial: %s)'%{g:c for g,c in live.items() if 0<c<nz[g]} if any(0<c<nz[g] for g,c in live.items()) else '','#nonmono gens',ng)
