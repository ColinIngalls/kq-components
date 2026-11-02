# m2box: membership jobs for the Nookala families (adapted from classify/known/make_membership.py)
import os, re, glob, sys, json
CL = os.environ.get('CLASSIFY_DIR', os.path.expanduser('~/scratch/classify'))  # checkout of the classification code
tail = open(os.path.join(CL, 'known', 'membership_tail.m')).read()
head = lambda p: open(p).read().split('// Stage C: one fibre component.')[0]
field = lambda h, nm: re.search(r'\b' + nm + r' := ([^;]*);', h).group(1)
jobs = json.load(open('nook_strata.json'))
for name, sids in jobs.items():
    for sid in sids:
        paths = sorted(glob.glob(os.path.join(CL, 'stageK', 'st%03d_*.m' % sid))) + sorted(glob.glob(os.path.join(CL, 'stageRC', 'st%03d_*[0-9].m' % sid)))
        if not paths: print('no candidates', name, sid); continue
        h0 = head(paths[0]); cands = []
        for p in paths:
            g = field(head(p), 'Gens')
            g = re.sub(r'^\[\s*R\s*\|', '[ StR |', g.strip()); g = re.sub(r'\bc\[', 'cc[', g); g = re.sub(r'\bs(\d+)\b', r'ss\1', g); g = re.sub(r'\bz\b', 'zc', g)
            cands.append(f'<"{os.path.basename(p)[:-2]}", {g}>')
        blk = (f'KnownName := "{name}"; StId := {sid};\n'
               f'StN := {field(h0, "N")}; StE := {field(h0, "E")}; StP := {field(h0, "P")}; StNC := {field(h0, "NC")};\n'
               f'StWords := {field(h0, "Words")};\n'
               'StK<zc> := CyclotomicField(StN);\nmS0 := #StP;\n'
               'if mS0 gt 0 then StF := RationalFunctionField(StK, mS0); else StF := StK; end if;\n'
               'ss1 := mS0 ge 1 select StF.1 else StF!1; ss2 := mS0 ge 2 select StF.2 else StF!1; ss3 := mS0 ge 3 select StF.3 else StF!1;\n'
               'StR<[cc]> := PolynomialRing(StF, StNC);\n'
               'Cands := [*\n  ' + ',\n  '.join(cands) + ' *];\n')
        open(f'memb_{name}__{sid:03d}.m', 'w').write(open(name + '.m').read() + '\n' + blk + tail)
        print('job', name, sid, len(cands), 'candidates')
