"""IM-N1: NIST SRM 2137 SIMS table vs our implant moment sets and SUPREM-IV.GS default (PREREG v0.02).
Run: python3 nist_compare.py  (needs the implant repo installed; SUPREM4_HOME for the SUPREM row)."""
import os, subprocess, numpy as np
from implant_diffusion import range_tables as rt
from implant_diffusion.moments import measure_moments
from implant_diffusion.profiles import build_profile
H = os.path.dirname(os.path.abspath(__file__))
rows = [l.split(',') for l in open(os.path.join(H, 'nist_srm2137_table1.csv')) if l[0].isdigit()]
xm = np.array([float(a) for a, b in rows]); cm = np.array([float(b) for a, b in rows])
X0 = 0.020                                   # the table starts here; models cut the same way
def mom(x, c, cut=True):
    k = (x >= X0) & (x <= 0.320) if cut else slice(None)
    m = measure_moments(x[k], c[k]); return m['Rp_um'], m['dRp_um']
meas = mom(xm, cm)
x = np.linspace(0, 0.6, 6001)
out = [('NIST SRM 2137 SIMS (10B)', *meas, '')]
rp, drp = rt.range_statistics('boron', 50); g = rt.gibbons_moments('boron', 50)
cg, _ = build_profile(x, 1e15, rp, drp, 0.0, 3.0, model='gaussian') if False else (None, None)
from implant_diffusion.profiles import gaussian_profile
out.append(('ICF Table 8.1 (Gaussian)', *mom(x, gaussian_profile(x, 1e15, rp, drp)), f'printed Rp {rp:.4f}, dRp {drp:.4f}'))
cpg, _ = build_profile(x, 1e15, g[0], g[1], g[2], g[3], model='pearson')
out.append(('Gibbons 1975 (Pearson IV)', *mom(x, cpg), f'printed Rp {g[0]:.4f}, dRp {g[1]:.4f}'))
home = os.environ.get('SUPREM4_HOME')
if home:
    deck = """option quiet
mode one.dim
line x loc=0 spacing=0.002 tag=top
line x loc=0.6 spacing=0.004
line x loc=2.0 spacing=0.05 tag=bottom
region silicon xlo=top xhi=bottom
bound exposed xlo=top xhi=top
init boron conc=1e10 orient=100
implant boron dose=1e15 energy=50 pearson
select z=boron
echo PROF
print.1d
"""
    open('/tmp/nist_s4.in', 'w').write(deck)
    env = dict(os.environ, SUP4KEYFILE=f'{home}/data/suprem.uk', SUP4MODELRC=f'{home}/data/modelrc', SUP4IMPDATA=f'{home}/data/sup4gs.imp')
    log = subprocess.run([f'{home}/bin/suprem', '/tmp/nist_s4.in'], capture_output=True, text=True, env=env).stdout
    xs, cs = [], []
    for ln in log.split('PROF', 1)[1].splitlines():
        p = ln.split()
        try: xs.append(float(p[0])); cs.append(float(p[1]) - 1e10)
        except (ValueError, IndexError): pass
    out.append(('SUPREM-IV.GS default (11B table)', *mom(np.array(xs), np.array(cs)), ''))
print('| profile | Rp (um) | dRp (um) | Rp / NIST | dRp / NIST | in band (10 % / 20 %) | note |\n|---|---|---|---|---|---|---|')
for n, a, b, note in out:
    ra, rb = a / meas[0], b / meas[1]
    ok = '' if n.startswith('NIST') else ('yes' if abs(ra - 1) <= .10 and abs(rb - 1) <= .20 else 'NO')
    print(f'| {n} | {a:.4f} | {b:.4f} | {ra:.3f} | {rb:.3f} | {ok} | {note} |')
print(f'\nAll moments over 0.020-0.320 um, the span of the certificate table. Table dose {np.trapezoid(cm, xm*1e-4):.3e} vs certified 1.018e15 (+-0.035e15) total.')
