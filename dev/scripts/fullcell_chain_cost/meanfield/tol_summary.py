# KIM-227 item 6: one line per (gradient path, block, tolerance pair) from the tol_*.md files:
# the median seconds over the five points, the working-tolerance pair in the same job, steps
# at θ*, and the worst log-density and gradient errors against the tight reference.
#   python3 -I tol_summary.py   (KIM227_OUT: the output directory, with run1/, run2/ and run3/)
import re, statistics, sys, glob
import os
D=os.environ.get("KIM227_OUT", "/fred/oz022/tkimpson/infercell-kim227-2026-11-29")
TOLS=[(1e-10,1e-8),(1e-9,1e-7),(1e-8,1e-6),(1e-7,1e-6),(1e-6,1e-6),(1e-5,1e-5),(1e-6,1e-8),(1e-3,1e-8),(1e-12,1e-10)]
print("| lever | block | k | abstol/reltol | median s (5 pts) | pair s (working tol) | ratio (noisy for none, vnorm: shared nodes) | steps star | max abs dlogp | max rel dg (non-zero pts) | dg rel at star | dg abs at zero |")
print("|" + "---|" * 12)
for L,run in (("none","run1"),("vnorm","run1"),("adjoint","run2")):
  for P in ("GE","MET"):
    for k in range(1,10):
      f=f"{D}/{'run3' if k==9 else run}/tol_{L}_{P}_{k}.md"   # pair 9 ran later, into run3
      if k==9 and L=="vnorm": continue
      try: s=open(f).read()
      except: print(f"| {L} | {P} | {k} | missing |"); continue
      pair=float(re.search(r"at θ\*, ([0-9.]+) s",s).group(1))
      rows=[r.split("|")[1:-1] for r in s.splitlines() if re.match(r"\| (zero|star|box\d) ",r)]
      secs=[float(r[1]) for r in rows]; dl=[float(r[4]) for r in rows]; dg=[float(r[5]) for r in rows]; rel=[float(r[7]) for r in rows]
      star=[r for r in rows if r[0].strip()=="star"][0]; zero=[r for r in rows if r[0].strip()=="zero"][0]
      nz=[float(r[7]) for r in rows if r[0].strip()!="zero"]
      a,b=TOLS[k-1]; ms=statistics.median(secs)
      print(f"| {L} | {P} | {k} | {a:g}/{b:g} | {ms:.1f} | {pair:.1f} | {ms/pair:.2f} | {star[2].strip()} | {max(dl):.2e} | {max(nz):.2e} | {float(star[7]):.2e} | {float(zero[5]):.2e} |")
