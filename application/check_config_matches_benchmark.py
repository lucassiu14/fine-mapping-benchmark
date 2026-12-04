#!/usr/bin/env python3
"""Assert the application runs the SAME FB model as the benchmark.

The application and the benchmark reach beatrice_joint.py by different routes --
a .pbs flag block here, R/wrapper_fb_joint.R's argument vector there -- so a
hyperparameter can move on one side and not the other. That already happened:
every application run before 2026-12-04 silently used beatrice_joint.py's stale
CLI defaults (sigma_sq 0.0899, sparse_concrete 51, n_caus 10, prior_mass 0.0)
while the paper reported the s400 configuration.

This compares the EFFECTIVE value of every model flag on both sides, resolving
anything unpassed to the CLI default, and exits non-zero on any disagreement.
Flags agreeing *because both sides sit on the same CLI default* are reported as
such -- that is a real match, but a fragile one: moving a default moves both.

  python check_config_matches_benchmark.py                   # defaults below
  python check_config_matches_benchmark.py --benchmark-ref main

Needs the benchmark branch in the same clone (read via `git show`), the FB
checkout for the CLI defaults, and application/03_fb_xregion.pbs.
"""
import argparse, os, re, subprocess, sys

ap = argparse.ArgumentParser()
ap.add_argument("--repo", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."),
                help="the benchmark clone holding both branches")
ap.add_argument("--benchmark-ref", default="feat/fb-xregion-gpu",
                help="git ref carrying run_benchmark_job.R and wrapper_fb_joint.R")
ap.add_argument("--fb-dir", default=os.environ.get("FB_DIR", ""),
                help="FB checkout, for beatrice_joint.py's CLI defaults. "
                     "Defaults to $FB_DIR; falls back to ../../functional-beatrice")
ap.add_argument("--pbs", default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                              "03_fb_xregion.pbs"))
a = ap.parse_args()


def git_show(path):
    return subprocess.run(["git", "-C", a.repo, "show", f"{a.benchmark_ref}:{path}"],
                          capture_output=True, text=True, check=True).stdout


fb = a.fb_dir or os.path.join(os.path.dirname(os.path.abspath(__file__)),
                              "..", "..", "functional-beatrice")
bj_path = os.path.join(fb, "beatrice_joint.py")
if not os.path.exists(bj_path):
    sys.exit(f"no beatrice_joint.py at {bj_path}; pass --fb-dir or set $FB_DIR")

bj = open(bj_path).read()
# absl, not argparse: flags.DEFINE_<type>('name', <default>, ...)
CLI = {m.group(2): m.group(3).strip() for m in
       re.finditer(r"flags\.DEFINE_(\w+)\(\s*'([A-Za-z0-9_]+)'\s*,\s*([^,\)]+)", bj)}
if not CLI:
    sys.exit("parsed no flags out of beatrice_joint.py -- has it moved off absl?")

R = git_show("scripts/hpc/run_benchmark_job.R")
blk = R[R.index("functional_beatrice = list("):R.index("sparsepro           = list(")]
# NB [A-Za-z_][A-Za-z0-9_]* -- keys carry digits (lambda_l1, hierarchy_M)
BENCH = dict(re.findall(r"([A-Za-z_][A-Za-z0-9_]*)\s*=\s*([0-9][0-9.eE+-]*)", blk))
pm = re.search(r"prior_mass\s*=\s*([0-9.eE+-]+)", R)
if pm:
    BENCH["prior_mass"] = pm.group(1)          # added to .FBj, outside the list

W = git_show("R/wrapper_fb_joint.R")
WDEF = {m.group(1): m.group(3).strip().strip('"') for m in
        re.finditer(r'"--([A-Za-z0-9_]+)",\s*as\.character\((?:as\.integer\()?'
                    r'gv\("([A-Za-z0-9_]+)",\s*([^)]+)\)', W)}

pbs = open(a.pbs).read()
inv = pbs[pbs.index('python "${FB_DIR}/beatrice_joint.py"'):]
inv = inv[:inv.index("\nsection")]
# NB [A-Z0-9_]+ -- env vars carry digits too (FB_LAMBDA_L1)
APP = {m.group(1): (m.group(2) or m.group(3)) for m in
       re.finditer(r"--([A-Za-z0-9_]+)\s+(?:\"\$\{[A-Z0-9_]+:-([^}]+)\}\"|([^\s\\\"]+))", inv)}

MODEL = ["n_caus", "sigma_sq", "sparse_concrete", "gamma", "gamma_key", "gamma_coverage",
         "gamma_selection", "prior_regularisation", "lambda_l1", "hierarchy_M", "prior_mass",
         "rss_z_rescale", "max_iter", "temp_lower_bound", "MCMC_samples",
         "posterior_completion", "completion_seeds", "completion_width", "completion_rounds",
         "prior_head", "allow_dup"]


def norm(v):
    if v is None:
        return None
    v = str(v).strip().strip("'\"")
    try:
        return f"{float(v):.12g}"
    except ValueError:
        return v


print(f"benchmark ref : {a.benchmark_ref}")
print(f"FB checkout   : {os.path.realpath(fb)}")
print(f"application   : {os.path.relpath(a.pbs)}\n")
print(f"{'flag':22s} {'benchmark':22s} {'application':22s} how they agree")
print("-" * 100)

bad, shared_default = [], []
for k in MODEL:
    cd = CLI.get(k)
    if cd is None:
        bad.append((k, "NOT A FLAG", "NOT A FLAG"))
        print(f"{k:22s} {'?':22s} {'?':22s} *** no such flag in beatrice_joint.py ***")
        continue
    b, ap_ = BENCH.get(k, WDEF.get(k, cd)), APP.get(k, cd)
    ok = norm(b) == norm(ap_)
    if not ok:
        bad.append((k, norm(b), norm(ap_)))
    if k in BENCH and k in APP:
        src = "both explicit"
    elif k in APP:
        src = "app explicit; bench wrapper/default"
    elif k in BENCH:
        src = "bench explicit; app on CLI default"
    else:
        src = "both on the CLI default"
        shared_default.append(k)
    print(f"{k:22s} {str(norm(b)):22s} {str(norm(ap_)):22s} "
          f"{'' if ok else '*** DIFFER *** '}{src}")

print()
if shared_default:
    print(f"NOTE: {len(shared_default)} flag(s) match only because both sides take "
          f"beatrice_joint.py's default: {', '.join(shared_default)}.\n"
          f"      Moving a default moves both at once -- intended here, but it means "
          f"these are not independently pinned.")
if bad:
    print("\nFAIL -- the application does NOT run the benchmark's model:")
    for k, b, ap_ in bad:
        print(f"  {k}: benchmark {b}  vs  application {ap_}")
    sys.exit(1)
print("\nPASS -- the application runs the benchmark's model, flag for flag "
      f"({len(MODEL)} flags checked).")
