"""Reproduce the finite checks. Run with Python 3.10+ and assertions enabled."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
ATLAS = ROOT / "atlas"
TREES = ROOT / "h_supplement"
HAM = ROOT / "hamilton"
CORE = ROOT / "core"
FIVE = ROOT / "five"
ISING = ROOT / "ising"
RESIDUES = ROOT / "residues"
PY = [sys.executable, "-B", "-X", "utf8"]


def hashes(folder):
    seen = set()
    for row in (folder / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected, name = row.split("  ", 1)
        path = (folder / name).resolve()
        assert path.is_relative_to(folder) and path not in seen, name
        seen.add(path)
        h = hashlib.sha256()
        with path.open("rb") as f:
            for b in iter(lambda: f.read(1024 * 1024), b""):
                h.update(b)
        assert h.hexdigest() == expected, name
    print("SHA-256", folder.name, len(seen), "OK")


def compare(d, name, command, cwd=None):
    print("Checking", name, flush=True)
    got = subprocess.run(command, cwd=cwd or d, text=True, encoding="utf-8",
                         stdout=subprocess.PIPE, check=True).stdout
    want = (d / (name + ".txt")).read_text(encoding="utf-8")
    if got.splitlines() != want.splitlines():
        for i, (x, y) in enumerate(itertools.zip_longest(
                got.splitlines(), want.splitlines()), start=1):
            if x != y:
                raise AssertionError((name, "line", i, "observed", x, "expected", y))
    print(name, "OK", flush=True)


def basics():
    raw = (HAM / "interference.html").read_text(encoding="utf-8")
    data = raw.split('<script id="data" type="application/json">')[1].split("</script>")[0]
    assert json.loads(data) == json.loads((HAM / "examples.json").read_text(encoding="utf-8"))
    for d, name in [(TREES, "check_forest_h"), (TREES, "bridge"),
                    (TREES, "walks"), (TREES, "replace"),
                    (TREES, "phase_projection"),
                    (HAM, "phases"), (HAM, "tour_checks"),
                    (HAM, "bias"), (HAM, "field")]:
        compare(d, name, PY + [name + ".py"])


def cpp(tmp, group, flags):
    checks = {"counts": [(HAM, "bip_min"), (HAM, "all_lengths"), (HAM, "extremal")],
              "tours": [(HAM, "reconnect"), (HAM, "exceptions"), (HAM, "low")],
              "dirac": [(HAM, "dirac")],
              "flux": [(HAM, "flux_dense")],
              "critical": [(HAM, "critical")],
              "pentagons": [(HAM, "pentagons")],
              "lattice": [(HAM, "tour_lattice")],
              "bits": [(RESIDUES, "block_excess")],
              "fields": [(CORE / "spectrum", "cycles"), (CORE / "spectrum", "wheel")],
              "ordering": [(CORE / "ordering", "sign")],
              "totals": [(HAM, "totals"), (HAM, "total_ext")],
              "paths": [(HAM, "transitions")],
              "turns": [(HAM, "paths_by_pairs")],
              "hosts": [(HAM, "dense"), (HAM, "multipartite"), (HAM, "two_cliques")],
              "trees": [(TREES, "check_short"), (TREES, "response")],
              "invariants": [(ISING, "separation"), (ISING, "shortlist"), (ISING, "scalar")]}
    for k, cases in checks.items():
        if group not in (k, "all"):
            continue
        for d, stem in cases:
            exe = tmp / (stem + (".exe" if os.name == "nt" else ""))
            command = [os.getenv("CXX", "g++"), "-std=c++17", "-O3", *flags,
                       "-UNDEBUG", stem + ".cpp", "-o", str(exe)]
            print("Compiling", stem, flush=True)
            subprocess.run(command, cwd=d, check=True)
            args = [str(ATLAS / "results")] if stem in ("response", "separation", "shortlist", "scalar") else []
            if stem == "wheel":
                args = ["223", "7168"]
            if stem == "total_ext":
                args = ["0", "4"]
            compare(d, stem, [str(exe), *args])
            if stem == "flux_dense":
                compare(HAM, "flux_cases", [str(exe), "--cases"])
            if stem == "block_excess":
                for test in ("block_relations", "cycle_checks"):
                    compare(RESIDUES, test, PY + [test + ".py"])
            if stem == "transitions":
                for test in ("path_lifts", "rectangle_energy", "field_sweep", "symmetric_fields"):
                    compare(HAM, test, PY + [test + ".py"])
            if stem == "paths_by_pairs":
                for test in ("marked_paths", "odd_turns", "turn_energy"):
                    compare(HAM, test, PY + [test + ".py"])
            if stem == "tour_lattice":
                compare(HAM, "tour_groups", PY + ["tour_groups.py"])
                compare(HAM, "tour_energy", PY + ["tour_energy.py"])
            if stem == "pentagons":
                compare(HAM, "pentagon_spin", PY + ["pentagon_spin.py"])
            if stem == "dirac":
                compare(HAM, "burnside", PY + ["burnside.py"])
                by_rank = {int(f[1]): int(f[3]) for line in (HAM / "dirac.txt").read_text(encoding="utf-8").splitlines()
                           if (f := line.split())[0] == "n"}
                by_orbits = {int(f[0]): int(f[6]) for line in (HAM / "burnside.txt").read_text(encoding="utf-8").splitlines()
                             if (f := line.split())[0].isdigit()}
                assert by_rank == by_orbits and set(by_rank) == set(range(4, 12))
                print("Independent host totals agree:", sum(by_rank.values()), flush=True)


def numeric(tmp):
    for stem, count, fixed in (("profile", 145, 3), ("finite_states", 225, 7)):
        print("Recomputing", stem, flush=True)
        subprocess.run(PY + [str(HAM / (stem + ".py"))], cwd=tmp, check=True)
        def rows(folder):
            with (folder / (stem + ".csv")).open(encoding="utf-8", newline="") as f:
                return list(csv.reader(f))
        x, y = rows(tmp), rows(HAM)
        assert x[0] == y[0] and len(x) == len(y) == count + 1
        for i, (u, v) in enumerate(zip(x[1:], y[1:]), start=2):
            assert len(u) == len(v) == len(x[0]) and u[:fixed] == v[:fixed], (stem, i)
            for a, b in zip(u[fixed:], v[fixed:]):
                assert math.isfinite(float(a)) and math.isclose(
                    float(a), float(b), rel_tol=2e-8, abs_tol=2e-8), (stem, i, a, b)
        print(stem, count, "rows OK")


def main():
    if not __debug__:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hashes", action="store_true", help="check both manifests")
    parser.add_argument("--flux", action="store_true", help="planar phase sums and independent integral Hamilton difference certificates")
    parser.add_argument("--hosts", action="store_true", help="Dense ferromagnets, order potentials and marked degrees")
    parser.add_argument("--probes", action="store_true", help="Opposite fields, overlap and exact switch intervals")
    parser.add_argument("--probe-levels", action="store_true", help="Six-spin spectral enclosures by integer determinants")
    parser.add_argument("--reversals", action="store_true", help="Thirteen-spin crossings, minimax barriers and thermal response")
    parser.add_argument("--splitting", action="store_true", help="First excited energies, gap crossing, weighted triangles and product-state contrast")
    parser.add_argument("--finite-levels", action="store_true", help="Exact finite Curie-Weiss grids, cubic oscillator, one- and two-copy residuals")
    parser.add_argument("--coherence", action="store_true", help="Real-time Ising readout, signed rectangles and local observation orders")
    parser.add_argument("--marginals", action="store_true", help="Sharp active-spin orders for signed bipartite cycles")
    parser.add_argument("--cm-modes", action="store_true", help="Two CM points, the Bose spectrum and the two walks")
    parser.add_argument("--ordering", action="store_true", help="Spin crossings and the numerator 41")
    parser.add_argument("--cm-orbits", action="store_true", help="Signed CM sums at 17 and 41 block spins")
    parser.add_argument("--spectrum", action="store_true", help="Part XVI determinant, directed graphs and primitive orbits")
    parser.add_argument("--trace-moments", action="store_true", help="Energy moments, Hankel determinants and length mixtures")
    parser.add_argument("--spectral-fourier", action="store_true", help="Nonreal count, cosine coefficients and decay rates")
    parser.add_argument("--spectral-fields", action="store_true", help="CM class sums and prime densities")
    parser.add_argument("--spectral-phases", action="store_true", help="Branch phases, CM traces, contact order and readout")
    parser.add_argument("--rational", action="store_true", help="Rational trajectories, valuation tables and local roots at 79")
    parser.add_argument("--syndromes", action="store_true", help="Hamming and Reed-Muller checks with integer carries")
    parser.add_argument("--resonance", action="store_true", help="Equal-weight signs, adjoint identities and prime certificates")
    parser.add_argument("--pathlength", action="store_true", help="Ordinary paths, period transfer and reconstruction")
    parser.add_argument("--pathlength-full", action="store_true", help="Long weight-eleven path integration (optional)")
    parser.add_argument("--raising", action="store_true", help="Raising depth by nine and equal-weight independence")
    parser.add_argument("--chord", action="store_true", help="Ordinary chord bases, rational constants and binary tests")
    parser.add_argument("--forcing", action="store_true", help="Finite resonances, merged time, residue profiles and groups")
    parser.add_argument("--goodprimes", action="store_true", help="Prime tables to 15,000, twin pairs, classes modulo 6 and moment theorems")
    parser.add_argument("--orbittrace", action="store_true", help="Global residues, degree, monodromy and curvature cutoff")
    parser.add_argument("--twoheights", action="store_true", help="Two coefficients, prime witnesses, and signal recovery")
    parser.add_argument("--onebracket", action="store_true", help="First variation and equal-weight recovery")
    parser.add_argument("--bitcurve", action="store_true", help="Two-scale spacing and even and odd depth certificates")
    parser.add_argument("--crossings", action="store_true", help="Hamilton signs, exchange traces and period windows")
    parser.add_argument("--weightflow", action="store_true", help="Specializations, ordered periods and elliptic recovery")
    parser.add_argument("--carry-law", action="store_true", help="Conditional local limit and binary census")
    parser.add_argument("--binary-residue", action="store_true", help="Binary pole residues, valuations, and limiting law")
    parser.add_argument("--parity-flow", action="store_true", help="Even shifts and the graded 2-adic reduction")
    parser.add_argument("--rank-flow", action="store_true", help="Rank moments, a single positive measure and both radical branches")
    parser.add_argument("--square-probes", action="store_true", help="Positive T-join projections, unequal grids and 5-adic curves")
    parser.add_argument("--ternary", action="store_true", help="5-adic lines, three poles and Taylor rank")
    parser.add_argument("--ternary-jets", action="store_true", help="Rebuild the 5-adic Taylor coefficient table (slow)")
    parser.add_argument("--fluctuations", action="store_true", help="three digit sums, residues and determinant checks")
    parser.add_argument("--cube", action="store_true", help="order-twelve orbits, elliptic products and phase histograms")
    parser.add_argument("--cusp", action="store_true", help="constant roots at a pole and a uniform interval bound")
    parser.add_argument("--branches", action="store_true", help="six poles, rational CM values, the determinant and two permutation groups")
    parser.add_argument("--trace41", action="store_true", help="CM actions at 41, quotient maps, the trace tests and the two marked states")
    parser.add_argument("--marked", action="store_true", help="marked prime sets, theta pair, local lifts and the bracket law at 41")
    parser.add_argument("--sections-full", action="store_true", help="also regenerate all nine plane equations and check small powers with python-flint")
    parser.add_argument("--sections", action="store_true", help="periods, residues, CM slopes and nine-prime interpolation")
    parser.add_argument("--jacobian-full", action="store_true", help="include the two point counts, local residues and stable Cartier image with python-flint")
    parser.add_argument("--jacobian", action="store_true", help="reconstruct the zeta numerator mod 41 and bound geometric factors")
    parser.add_argument("--contacts-full", action="store_true", help="include finite-field leading coefficients and 8 eliminants with python-flint")
    parser.add_argument("--contacts", action="store_true", help="compare local intersection orders, a marked resultant and quadratic characters")
    parser.add_argument("--density", action="store_true", help="11-adic zero count and two finite layers")
    parser.add_argument("--finite", action="store_true", help="Pair law, spin inversion and finite particle corrections")
    parser.add_argument("--core", action="store_true", help="Packing thresholds, exact spin gaps and the soliton correspondence")
    parser.add_argument("--five", action="store_true", help="Edge packings, signed traces and transverse-field spectra")
    parser.add_argument("--queries", action="store_true", help="Exact Walsh and Hamiltonian phase queries")
    parser.add_argument("--critical", action="store_true", help="Dirac boundary counts, Fourier coefficients and energy splitting")
    parser.add_argument("--python", action="store_true", help="run standard-library checks")
    parser.add_argument("--orbits", action="store_true", help="signing orbits, 2-factors, finite phase distributions and rings")
    parser.add_argument("--exceptions", action="store_true", help="direct labelled census, local factors and path ranks")
    parser.add_argument("--conditioned", action="store_true", help="conditional tour rank, rotation and unequal sign checks")
    parser.add_argument("--matching", action="store_true", help="tour maxima, mixed differences, exchange models and disjoint circles")
    parser.add_argument("--odd-total", action="store_true", help="odd-order total, finite proof cases and matching identities")
    parser.add_argument("--long-cycles", action="store_true", help="rectangles, triangle histograms and simple cycle means")
    parser.add_argument("--response", action="store_true", help="critical derivatives, signs and recovery by rounding")
    parser.add_argument("--sparse", action="store_true", help="polynomial bounds for sparse hosts")
    parser.add_argument("--locality", action="store_true", help="cycle checks, biased probabilities and orders of energy gaps")
    parser.add_argument("--higher", action="store_true", help="exact first differences at orders 15, 19 and 20")
    parser.add_argument("--readout", action="store_true", help="local spectra and exact cycle differences (NumPy)")
    parser.add_argument("--spin", action="store_true", help="spin, tails and invariant checks")
    parser.add_argument("--page", action="store_true", help="test the HTML logic with Node.js and the embedded intervals with Python")
    parser.add_argument("--numeric", action="store_true", help="regenerate the numeric CSVs (NumPy)")
    parser.add_argument("--cpp", nargs="?", const="all", choices=("counts", "hosts", "trees", "invariants", "tours", "dirac", "flux", "critical", "pentagons", "lattice", "paths", "turns", "bits", "totals", "ordering", "fields", "all"))
    parser.add_argument("--cxxflag", action="append", default=[], help="repeat for each compiler option")
    parser.add_argument("--atlas", action="store_true", help="recheck all archived tables and witnesses")
    parser.add_argument("--all", action="store_true", help="all of the above, including slower checks")
    opt = parser.parse_args()
    defaults = not any([opt.hashes, opt.flux, opt.critical, opt.hosts, opt.probes, opt.probe_levels, opt.reversals, opt.splitting, opt.finite_levels, opt.coherence, opt.marginals, opt.cm_modes, opt.ordering, opt.cm_orbits, opt.spectrum, opt.trace_moments, opt.spectral_fourier, opt.spectral_fields, opt.spectral_phases, opt.rational, opt.rank_flow, opt.parity_flow, opt.resonance, opt.pathlength, opt.pathlength_full, opt.raising, opt.chord, opt.forcing, opt.goodprimes, opt.orbittrace, opt.twoheights, opt.onebracket, opt.bitcurve, opt.crossings, opt.weightflow, opt.carry_law, opt.binary_residue, opt.syndromes, opt.square_probes, opt.ternary, opt.ternary_jets, opt.fluctuations, opt.cube, opt.cusp, opt.branches, opt.trace41, opt.marked, opt.sections_full, opt.sections, opt.jacobian_full, opt.jacobian, opt.contacts_full, opt.contacts, opt.density, opt.finite, opt.core, opt.five, opt.queries, opt.python, opt.orbits, opt.exceptions, opt.conditioned, opt.odd_total, opt.matching, opt.long_cycles, opt.response, opt.sparse, opt.spin, opt.readout, opt.higher, opt.locality, opt.page, opt.numeric, opt.cpp, opt.atlas, opt.all])
    if opt.hashes or defaults or opt.all:
        hashes(ROOT)
        hashes(ATLAS)
    if opt.python or defaults or opt.all:
        basics()
    if opt.probes or opt.all:
        for name in ("probes", "probe_switch", "probe_roots"):
            compare(CORE, name, PY + [name + ".py"])
    if opt.probe_levels or opt.all:
        compare(CORE, "probe_levels", PY + ["probe_levels.py"])
    if opt.hosts or opt.all:
        for name in ("order", "hosts"):
            compare(CORE, name, PY + [name + ".py"])
    if opt.reversals or opt.all:
        for name in ("wells", "strong", "barriers", "six_rows", "thermal", "tails",
                     "anchors", "field_cover"):
            compare(CORE / "reversals", name, PY + [name + ".py"])
    if opt.splitting or opt.all:
        for name in ("triangle_check", "interlace", "gap_tails", "walsh_layers", "gap_cover"):
            compare(CORE / "splitting", name, PY + [name + ".py"])
    if opt.finite_levels or opt.all:
        for name in ("finite_levels", "two_levels"):
            compare(CORE / "finite" / "levels", name, PY + [name + ".py"])
    if opt.coherence or opt.all:
        for name in ("coherence", "onset"):
            compare(CORE / "coherence", name, PY + [name + ".py"])
    if opt.marginals or opt.all:
        for name in ("cycles", "hahn", "sampling"):
            compare(HAM / "marginals", name, PY + [name + ".py"])
    if opt.cm_modes or opt.all:
        for name in ("cm_primes", "cm_modes", "cm_thermal", "cm_spectra",
                     "cm_lattice", "cm_prefix", "cm_fluctuations", "cm_powers"):
            compare(CORE / "finite" / "cm_modes", name, PY + [name + ".py"])
    if opt.ordering or opt.all:
        compare(CORE / "ordering", "ordering", PY + ["ordering.py"])
    if opt.cm_orbits or opt.all:
        compare(CORE / "ordering", "orbits", PY + ["orbits.py"])
    if opt.spectrum or opt.all:
        compare(CORE / "spectrum", "spectrum", PY + ["spectrum.py"])
    if opt.trace_moments or opt.all:
        compare(CORE / "spectrum", "moments", PY + ["moments.py"])
    if opt.spectral_fourier or opt.all:
        compare(CORE / "spectrum", "fourier", PY + ["fourier.py"])
    if opt.spectral_fields or opt.all:
        compare(CORE / "spectrum", "fields", PY + ["fields.py"])
        compare(CORE / "spectrum", "ramified", PY + ["ramified.py"])
    if opt.spectral_phases or opt.all:
        for name in ("phases", "interference", "quartic", "contact", "centers"):
            compare(CORE / "spectrum", name, PY + [name + ".py"])
    if opt.rational or opt.all:
        for name in ("branches", "limits", "local", "plus", "exceptions", "direct"):
            compare(CORE / "finite" / "rational", name, PY + [name + ".py"])
    if opt.syndromes or opt.all:
        for name in ("verify", "transfer", "branch", "jet_certificate", "check_decoder", "window", "poles", "sharp", "disks"):
            compare(CORE / "finite" / "hamming" / "syndromes", name, PY + [name + ".py"])
    if opt.resonance or opt.all:
        for name in ("identity", "balls", "verify"):
            compare(CORE / "finite" / "resonance", name, PY + [name + ".py"])
    if opt.pathlength or opt.all:
        for name in ("alphabet", "check_second", "confirm", "ordinary", "patterns", "plan", "projectors", "readout", "transfer"):
            compare(CORE / "finite" / "pathlength", name, PY + [name + ".py"])
    if opt.pathlength_full:
        for name in ("depth3",):
            compare(CORE / "finite" / "pathlength", name, PY + [name + ".py"])
    if opt.raising or opt.all:
        for name in ("contrast", "counts", "grid", "initial", "marks", "small", "symbol", "verify_columns", "words"):
            compare(CORE / "finite" / "raising", name, PY + [name + ".py"])
    if opt.chord or opt.all:
        for name in ("balanced", "chord", "cyclic", "denominator", "double", "flags", "frequency", "optimal", "smith", "tate", "terminal", "twocuts", "valuation", "walks"):
            compare(CORE / "finite" / "chord", name, PY + [name + ".py"])
    if opt.forcing or opt.all:
        for name in ("transformation", "collision", "quadratic", "shapes", "scenarios", "phase"):
            compare(CORE / "finite" / "forcing", name, PY + [name + ".py"])
    if opt.goodprimes or opt.all:
        for name in ("analyze", "moments", "points"):
            compare(CORE / "finite" / "goodprimes", name, PY + [name + ".py"])
    if opt.orbittrace or opt.all:
        for name in ("jets", "spectral", "finite", "profiles", "ranks", "signs"):
            compare(CORE / "finite" / "orbittrace", name, PY + [name + ".py"])
    if opt.twoheights or opt.all:
        for name in ("finite", "rational", "symbolic", "direct", "quadratic", "short", "quartic", "decode", "radix", "unconditional"):
            compare(CORE / "finite" / "twoheights", name, PY + [name + ".py"])
    if opt.onebracket or opt.all:
        for name in ("marked", "grid", "finite", "reflection"):
            compare(CORE / "finite" / "onebracket", name, PY + [name + ".py"])
    if opt.bitcurve or opt.all:
        for name in ("jets", "gap", "combine", "even", "odd"):
            compare(CORE / "finite" / "bitcurve", name, PY + [name + ".py"])
    if opt.crossings or opt.all:
        for name in ("pairs", "rings", "caps", "seams", "joins", "geometry",
                     "spins", "star", "cubic", "clocks", "fourier", "loops", "windows"):
            compare(CORE / "finite" / "crossings", name, PY + [name + ".py"])
    if opt.weightflow or opt.all:
        for name in ("terminal", "localized", "odd", "ordered", "triangular", "dual",
                     "spinbasis", "onepath", "jets", "moving", "period_law",
                     "period_bits", "reciprocal", "corridor"):
            compare(CORE / "finite" / "weightflow", name, PY + [name + ".py"])
    if opt.carry_law or opt.all:
        for name in ("moments", "blocks", "census"):
            compare(CORE / "finite" / "carrylaw", name, PY + [name + ".py"])
    if opt.binary_residue or opt.all:
        for name in ("digits", "checks", "outer", "lift", "mass", "old", "packet", "near", "two"):
            compare(CORE / "finite" / "binaryresidue", name, PY + [name + ".py"])
    if opt.parity_flow or opt.all:
        for name in ("evolution", "newton", "interval"):
            compare(CORE / "finite" / "parityflow", name, PY + [name + ".py"])
    if opt.rank_flow or opt.all:
        for name in ("finite", "lie", "cut", "degree", "one", "detection",
                     "linear", "alternating", "binary"):
            compare(CORE / "finite" / "rankflow", name, PY + [name + ".py"])
    if opt.square_probes or opt.all:
        for name in ("grid_check", "spin_check", "opposite", "symbols", "two_grids",
                     "label_rank", "hooks", "cone_check", "design14", "recover14",
                     "replicas", "scalar14", "scalar_grid", "scalar_finite",
                     "fixed_density", "complement"):
            compare(CORE / "finite" / "squareprobe", name, PY + [name + ".py"])
        compare(CORE / "finite" / "subpower", "three_poles", PY + ["three_poles.py"])
    if opt.ternary or opt.all:
        for name in ("ternary", "residue", "sections", "direct", "rank"):
            compare(CORE / "finite" / "ternary", name, PY + [name + ".py"])
    if opt.ternary_jets or opt.all:
        compare(CORE / "finite" / "ternary", "jets", PY + ["jets.py"])
    if opt.fluctuations or opt.all:
        for name in ("matrix", "residues", "digits"):
            compare(CORE / "finite" / "fluctuations", name, PY + [name + ".py"])
    if opt.cube or opt.all:
        for name in ("matrix", "orbits", "counts", "minima", "gluing"):
            compare(CORE / "finite" / "cube", name, PY + [name + ".py"])
    if opt.cusp or opt.all:
        for name in ("small", "seed", "curves", "poles", "rates"):
            compare(CORE / "finite" / "cusp", name, PY + [name + ".py"])
    if opt.branches or opt.all:
        for name in ("cm_pairs", "action", "span", "poles", "equation"):
            flags = ["--cxxflag=" + x for x in opt.cxxflag] if name == "equation" else []
            compare(CORE / "finite" / "branches", name, PY + [name + ".py"] + flags)
    if opt.trace41 or opt.all:
        for name in ("lattices", "cycle", "single", "joint", "spin"):
            compare(CORE / "finite" / "trace41", name, PY + [name + ".py"])
    if opt.marked or opt.all:
        for name in ("ray", "lift", "lines", "marked_theta", "eigen", "offset", "mass", "split", "direct"):
            compare(CORE / "finite" / "marked", name, PY + [name + ".py"])
    if opt.sections or opt.sections_full or opt.all:
        for name in ("structural", "even", "powers", "regular", "clockwork", "transfer"):
            compare(CORE / "finite" / "sections", name, PY + [name + ".py"])
    if opt.sections_full:
        for name in ("direct", "surface"):
            compare(CORE / "finite" / "sections", name, PY + [name + ".py"])
    if opt.jacobian or opt.jacobian_full or opt.all:
        for name in ("pencil", "law", "factors"):
            compare(CORE / "finite" / "jacobian", name, PY + [name + ".py"])
    if opt.jacobian_full:
        for name in ("points", "boundary", "residue", "invariant"):
            compare(CORE / "finite" / "jacobian", name, PY + [name + ".py"])
    if opt.contacts or opt.contacts_full or opt.all:
        for name in ("contact", "word", "class_sign"):
            compare(CORE / "finite" / "contacts", name, PY + [name + ".py"])
    if opt.contacts_full:
        for name in ("angular", "confirm"):
            compare(CORE / "finite" / "contacts", name, PY + [name + ".py"])
    if opt.density or opt.all:
        for name in ("jets", "layers"):
            compare(CORE / "finite" / "density", name, PY + [name + ".py"])
    if opt.finite or opt.all:
        for name in ("pair", "invert", "correction"):
            compare(CORE, name, PY + [name + ".py"])
    if opt.core or opt.all:
        for name in ("threshold", "audit", "fourth", "characters", "tunnel", "spectrum",
                     "soliton", "density", "centre", "detune", "magnetism"):
            compare(CORE, name, PY + [name + ".py"])
    if opt.five or opt.all:
        for name in ("census", "partitions", "short", "spins", "traces", "vertices"):
            compare(FIVE, name, PY + [name + ".py"])
    if opt.queries or opt.all:
        for name in ("query_checks", "tour_diameter", "query_modes"):
            compare(HAM, name, PY + [name + ".py"])
    if opt.critical or opt.all:
        compare(HAM, "critical_verify", PY + ["critical.py"])
        compare(HAM, "basis_checks", PY + ["basis_checks.py"])
        compare(HAM, "verify_bases", PY + ["verify_bases.py"])
        compare(HAM, "odd_checks", PY + ["odd_checks.py"])
    if opt.flux or opt.all:
        compare(HAM, "cube_flux", PY + ["cube_flux.py"])
        compare(HAM, "flux_hosts", PY + ["flux_hosts.py"])
        compare(HAM, "flux_verify", PY + ["flux_verify.py"])
    if opt.orbits or opt.all:
        for name in ("orbit_tours", "factor_bound", "orbit_phases", "orbit_rings"):
            compare(HAM, name, PY + [name + ".py"])
    if opt.exceptions or opt.all:
        compare(HAM, "small_exceptions", PY + ["small_exceptions.py"])
        compare(HAM, "twins", PY + ["twins.py"])
    if opt.conditioned or opt.all:
        compare(HAM, "conditioned", PY + ["conditioned.py"])
        compare(HAM, "affine", PY + ["affine.py"])
        compare(HAM, "clipped", PY + ["clipped.py"])
        compare(HAM, "ten", PY + ["ten.py"])
        compare(HAM, "nine", PY + ["nine.py"])
        compare(HAM, "half", PY + ["half.py"])
        compare(HAM, "growth", PY + ["growth.py"])
        compare(HAM, "fixed", PY + ["fixed.py"])
        compare(HAM, "chain", PY + ["chain.py"])
    if opt.matching or opt.all:
        for name in ("even_tours", "rect_orders", "exchange_pairs", "packing_spectrum", "bip_tours", "eight_max", "rank_two", "count_bands"):
            compare(HAM, name, PY + [name + ".py"])
    if opt.odd_total or opt.all:
        for name in ("odd_small", "odd_identity"):
            compare(HAM, name, PY + [name + ".py"])
    if opt.long_cycles or opt.all:
        compare(HAM, "profiles", PY + ["profiles.py"])
        compare(HAM, "longcycles", PY + ["longcycles.py"])
        compare(HAM, "starcuts", PY + ["starcuts.py"])
        compare(HAM, "biaslaw", PY + ["biaslaw.py"])
        compare(HAM, "total_paths", PY + ["total_paths.py"])
        compare(HAM, "lengths", PY + ["lengths.py"])
        compare(HAM, "length_limits", PY + ["length_limits.py"])
    if opt.response or opt.all:
        for name in ("response", "boundary", "recover"):
            compare(HAM, name, PY + [name + ".py"])
    if opt.sparse or opt.all:
        compare(HAM, "sparse", PY + ["sparse.py"])
    if opt.readout or opt.all:
        for name in ("readout", "holes"):
            compare(ISING, name, PY + [name + ".py"])
    if opt.locality or opt.all:
        compare(HAM, "locality", PY + ["locality.py"])
    if opt.higher or opt.all:
        for name in ("nineteen", "mass", "weights", "twenty", "separate20"):
            compare(ISING, name, PY + [name + ".py"])
    if opt.spin or opt.all:
        for name in ("spin", "degree", "patterns", "tails", "euler"):
            compare(ISING, name, PY + [name + ".py"])
    if opt.page or opt.all:
        compare(TREES, "test_triangle", ["node", "test_triangle.cjs"])
        compare(HAM, "test_page", ["node", "test_page.cjs"])
        compare(HAM, "test_eight", ["node", "test_eight.cjs"])
        compare(HAM, "test_chain", ["node", "test_chain.cjs"])
        compare(HAM, "test_response", ["node", "test_response.cjs"])
        compare(HAM, "response_page", PY + ["response_page.py"])
    if opt.cpp or opt.numeric or opt.all:
        with tempfile.TemporaryDirectory(prefix="ncv-") as td:
            if opt.cpp or opt.all:
                cpp(Path(td), "all" if opt.all else opt.cpp, opt.cxxflag)
            if opt.numeric or opt.all:
                numeric(Path(td))
    if opt.atlas or opt.all:
        subprocess.run(PY + ["src/recheck.py", "--witnesses"], cwd=ATLAS, check=True)
    print("Requested checks passed.")


if __name__ == "__main__":
    main()
