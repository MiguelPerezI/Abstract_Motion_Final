#!/usr/bin/env python3
"""
Independent validator for ~/Downloads/results.

Rebuilds K and the staircase product K x K from scratch (nothing is taken
from the result files except the declared complex and the facet/map data),
then checks, for every result directory:

  A. the complex K            -- facet list matches an independent build;
                                 for the torus, that it really is a torus
  B. K x K                    -- facet count and the printed vertex lists
                                 match the staircase convention of
                                 definition.md
  C. the cover                -- every facet of K x K is in >= 1 domain;
                                 domain vertex sets == non-'@' vertices
  D. the planners             -- each map is simplicial, the chain starts at
                                 pi_1 and ends at pi_2, and every
                                 consecutive pair is contiguous (Def. 2.3)
  E. summary.json             -- n_domains / domain_sizes / chain_lengths /
                                 coverage / all_domains_verified are true

Usage:  python3 validate_results.py [results_dir] [--verbose]
"""

import itertools
import json
import os
import re
import sys
from collections import defaultdict

# ---------------------------------------------------------------- complexes


def simplex_boundary(nv):
    """Facets of the boundary of the (nv-1)-simplex: all (nv-1)-subsets."""
    return [tuple(c) for c in itertools.combinations(range(nv), nv - 1)]


def csaszar_orbit(nv=7):
    """Csaszar torus as the Z/7 orbit of {0,1,3} and {0,2,3}, in the
    enumeration order used by the generator (`for k: for seed:`), derived
    here independently of the result files."""
    out = []
    for k in range(nv):
        for s in ((0, 1, 3), (0, 2, 3)):
            t = tuple(sorted((x + k) % nv for x in s))
            if t not in out:
                out.append(t)
    return out


def all_faces(facets):
    S = set()
    for f in facets:
        for r in range(1, len(f) + 1):
            for c in itertools.combinations(f, r):
                S.add(frozenset(c))
    return S


def staircase_product(facets, nv):
    """Facets of K x K, ordered exactly as definition.md section 3 says:
    first coordinate facet i, then second coordinate facet j, then
    staircase paths by INCREASING BITMASK (bit=0 advances in the first
    factor, bit=1 in the second)."""
    prod = []
    for F in facets:
        for G in facets:
            p, q = len(F) - 1, len(G) - 1
            for mask in range(2 ** (p + q)):
                if bin(mask).count("1") != q:
                    continue
                a = b = 0
                verts = [nv * F[a] + G[b]]
                for bit in range(p + q):
                    if (mask >> bit) & 1:
                        b += 1
                    else:
                        a += 1
                    verts.append(nv * F[a] + G[b])
                prod.append(tuple(verts))
    return prod


def euler_char(facets):
    bydim = defaultdict(int)
    seen = set()
    for f in facets:
        for r in range(1, len(f) + 1):
            for c in itertools.combinations(sorted(f), r):
                seen.add(c)
    for c in seen:
        bydim[len(c) - 1] += 1
    return sum((-1) ** d * n for d, n in bydim.items())


def check_surface(facets, nv, kind):
    """Structural sanity of K itself: a pure simplicial complex of the right
    dimension that really is the declared space (sphere / torus)."""
    msgs = []
    dim = len(facets[0]) - 1
    if any(len(f) - 1 != dim for f in facets):
        msgs.append("facets are not all of the same dimension")
    if len(set(frozenset(f) for f in facets)) != len(facets):
        msgs.append("duplicate facets")
    # every facet maximal
    fs = [frozenset(f) for f in facets]
    for i, f in enumerate(fs):
        for j, g in enumerate(fs):
            if i != j and f < g:
                msgs.append(f"facet {i} is a proper face of facet {j} (not maximal)")
    # closed manifold: every codim-1 face in exactly two facets
    counts = defaultdict(int)
    for f in fs:
        for c in itertools.combinations(sorted(f), dim):
            counts[frozenset(c)] += 1
    bad = {c: n for c, n in counts.items() if n != 2}
    if bad:
        msgs.append(f"{len(bad)} codim-1 faces not in exactly 2 facets "
                    f"(not a closed manifold)")
    chi = euler_char(facets)
    if kind == "torus":
        want = 0
    else:                       # sphere S^dim: chi = 2 if dim even else 0
        want = 2 if dim % 2 == 0 else 0
    if chi != want:
        msgs.append(f"Euler characteristic {chi} != {want} "
                    f"(not {kind} of dimension {dim})")
    # orientability (surfaces only): each vertex link must be a single cycle
    if dim == 2:
        for v in range(nv):
            link = set()
            for f in fs:
                if v in f:
                    link.add(frozenset(f - {v}))
            adj = defaultdict(set)
            for e in link:
                a, b = sorted(e)
                adj[a].add(b)
                adj[b].add(a)
            seen, stack = set(), [min(adj)] if adj else []
            while stack:
                x = stack.pop()
                if x in seen:
                    continue
                seen.add(x)
                stack.extend(adj[x])
            if len(seen) != len(adj):
                msgs.append(f"link of vertex {v} is not a single cycle "
                            f"(non-orientable?)")
    return msgs


# ------------------------------------------------------------------ parsing

RE_DOMAIN = re.compile(r"^---\s*domain\s+(\d+)\s*\((\d+)\s*facets?\)\s*---")
RE_FACET = re.compile(r"^\s*facet\s+(\d+):\s*(.*)$")
RE_VERT = re.compile(r"\((\d+),\s*(\d+)\)")


def parse_cover(path, nv):
    """-> (header, [(domain_idx, claimed_size, [(facet_id, [grid_ids])])])"""
    doms, cur = [], None
    header = ""
    with open(path) as fh:
        for line in fh:
            if line.startswith("KxK:"):
                header = line.strip()
            m = RE_DOMAIN.match(line)
            if m:
                cur = (int(m.group(1)), int(m.group(2)), [])
                doms.append(cur)
                continue
            m = RE_FACET.match(line)
            if m and cur is not None:
                fid = int(m.group(1))
                pairs = RE_VERT.findall(m.group(2))
                verts = [nv * int(a) + int(b) for a, b in pairs]
                cur[2].append((fid, verts))
    return header, doms


RE_DMAP = re.compile(r"^\s*map\s+(\d+):\s*$")


def parse_planners(path, nv):
    """-> [(domain_idx, claimed_size, [<map as dict grid_id -> K vertex>])]"""
    doms, cur, curmap = [], None, None
    with open(path) as fh:
        for line in fh:
            mh = re.match(r"^\s*reduced chain:\s*(\d+)\s*maps?\s*$", line)
            if mh and cur is not None:
                cur[3] = int(mh.group(1))
                continue
            m = re.match(r"^===\s*domain\s+(\d+):\s*(\d+)\s*facets?\s*===", line)
            if m:
                cur = [int(m.group(1)), int(m.group(2)), [], None]
                doms.append(cur)
                curmap = None
                continue
            m = RE_DMAP.match(line)
            if m and cur is not None:
                curmap = []
                cur[2].append(curmap)
                continue
            if curmap is not None and line.strip():
                toks = line.split()
                if len(toks) == nv:
                    curmap.extend(toks)
    out = []
    for idx, size, maps, hdr_n in doms:
        md = []
        for flat in maps:
            d = {}
            for gid, tok in enumerate(flat):
                if tok != "@":
                    d[gid] = int(tok)
            md.append(d)
        out.append((idx, size, md, hdr_n))
    return out


# ------------------------------------------------------------------- checks


def contiguity(A, B, sigma, Kfaces):
    """Def. 2.3: A(sigma) u B(sigma) must be a simplex of K."""
    u = set()
    for v in sigma:
        u.add(A[v])
        u.add(B[v])
    return frozenset(u) in Kfaces


def map_simplicial(A, sigma, Kfaces):
    return frozenset(A[v] for v in sigma) in Kfaces


def valid_facets_of_chain(chain, product, Kfaces):
    """Maximal set of facets of K x K on which the whole chain is a planner."""
    ok = []
    for fid, sigma in enumerate(product):
        good = True
        for m in chain:
            if not map_simplicial(m, sigma, Kfaces):
                good = False
                break
        if good:
            for A, B in zip(chain, chain[1:]):
                if not contiguity(A, B, sigma, Kfaces):
                    good = False
                    break
        if good:
            ok.append(fid)
    return ok


class Result:
    def __init__(self, name, kind):
        self.name = name
        self.kind = kind
        self.errors = []
        self.notes = []
        self.stats = {}

    def err(self, m):
        self.errors.append(m)

    def note(self, m):
        self.notes.append(m)

    @property
    def ok(self):
        return not self.errors


def validate_dir(d, verbose=False):
    name = os.path.basename(d.rstrip("/"))
    has_cover = os.path.exists(os.path.join(d, "cover.txt"))
    has_plan = os.path.exists(os.path.join(d, "planners.txt"))
    kind = "certificate" if (has_cover and has_plan) else "search-log"
    R = Result(name, kind)

    sp = os.path.join(d, "summary.json")
    if not os.path.exists(sp):
        R.err("no summary.json")
        return R
    try:
        J = json.load(open(sp))
    except Exception as e:
        R.err(f"summary.json unreadable: {e}")
        return R

    comp = J.get("complex") or {}
    nv = comp.get("nv")
    pc = (J.get("params") or {}).get("complex")
    if nv is None:
        # search-log families without a complex block: infer from params
        nv = {"circle": 3, "s2": 4, "s3": 5, "s4": 6, "s5": 7, "torus": 7}.get(pc)
        if nv is None:
            ch = J.get("best_chains")
            if ch and ch[0] and ch[0][0]:
                n = len(ch[0][0])
                nv = int(round(n ** 0.5))
                if nv * nv != n:
                    R.err(f"cannot determine complex (map length {n})")
                    return R
                R.note("complex assumed = torus (nv=7) from the map length; "
                       "summary.json has no complex/params block")
                pc = "torus"
            else:
                R.err("cannot determine complex / nv")
                return R
        else:
            R.note(f"complex inferred from params.complex={pc!r}")
    if pc is None:
        pc = {"∂Δ² (S¹)": "circle", "∂Δ³ (S²)": "s2", "∂Δ⁴ (S³)": "s3",
              "∂Δ⁵ (S⁴)": "s4", "∂Δ⁶ (S⁵)": "s5", "Császár torus": "torus"}.get(comp.get("name"))

    # ---- A. build K independently
    if pc == "torus":
        K_indep = csaszar_orbit(nv)
        kind = "torus"
    elif pc in ("circle", "s2", "s3", "s4", "s5"):
        K_indep = simplex_boundary(nv)
        kind = "sphere"
    else:
        R.err(f"unknown complex {pc!r}")
        return R

    declared = comp.get("facets")
    if declared is not None:
        if set(map(frozenset, declared)) != set(map(frozenset, K_indep)):
            R.err("declared facet SET of K != independent build "
                  f"(declared {len(declared)}, built {len(K_indep)})")
        if [tuple(f) for f in declared] != K_indep:
            R.note("same facet set, different ORDER from the independent "
                   "enumeration (facet ids follow the declared order)")
        K = [tuple(f) for f in declared]   # facet ids follow this order
    else:
        R.note("K rebuilt from the complex name (no facet list in "
               "summary.json); facet ids assume the generator's order")
        K = K_indep

    for m in check_surface(K, nv, kind):
        R.err("K: " + m)

    Kfaces = all_faces(K)
    product = staircase_product(K, nv)
    if declared is not None and comp.get("num_facets") not in (None, len(product)):
        R.err(f"num_facets {comp.get('num_facets')} != {len(product)}")
    if comp.get("ngrid") not in (None, nv * nv):
        R.err(f"ngrid {comp.get('ngrid')} != {nv*nv}")
    nfac = len(product)
    R.stats["facets_KxK"] = nfac

    prodset = set(product)
    if len(prodset) != nfac:
        R.err("staircase product has duplicate facets")

    # ---- C/D. certificates
    if has_cover:
        header, cover = parse_cover(os.path.join(d, "cover.txt"), nv)
        m = re.match(r"KxK:\s*(\d+) maximal facets;\s*cover with (\d+) domains", header)
        if not m:
            R.err(f"unparsable cover.txt header: {header!r}")
        else:
            if int(m.group(1)) != nfac:
                R.err(f"cover.txt says {m.group(1)} facets, built {nfac}")
        hdr_domains = int(m.group(2)) if m else len(cover)

        covered = defaultdict(list)
        allverts = defaultdict(set)
        for idx, size, facs in cover:
            if len(facs) != size:
                R.err(f"domain {idx}: header says {size} facets, lists {len(facs)}")
            ids = [f[0] for f in facs]
            if len(set(ids)) != len(ids):
                R.err(f"domain {idx}: repeated facet ids")
            vt = set()
            for fid, verts in facs:
                if not (0 <= fid < nfac):
                    R.err(f"domain {idx}: facet id {fid} out of range")
                    continue
                if tuple(verts) != product[fid]:
                    R.err(f"domain {idx}: facet {fid} vertex list {verts} "
                          f"!= staircase build {product[fid]}")
                if fid in covered:
                    R.note(f"facet {fid} appears in domains "
                           f"{covered[fid] + [idx]} (overlap)")
                covered[fid].append(idx)
                vt |= set(verts)
            allverts[idx] = vt
            if len(vt) > nv * nv:
                R.err(f"domain {idx}: impossible vertex count")
        missing = [f for f in range(nfac) if f not in covered]
        R.stats["covered"] = len(covered)
        R.stats["n_domains"] = len(cover)
        if missing:
            R.err(f"cover INCOMPLETE: {len(missing)} of {nfac} facets of KxK "
                  f"not in any domain (e.g. {missing[:8]})")
        else:
            R.note(f"cover complete: all {nfac} facets covered by "
                   f"{len(cover)} domains")
        if len(cover) != hdr_domains:
            R.err("cover.txt header domain count disagrees with the body")

        # star-cover certificates: every domain must really be a subset of
        # the star(v) x star(w) rectangle it claims.  (The `rectangles` array
        # is sorted, while the domains come out in solver order, so the two
        # are matched by containment rather than by index.)
        if J.get("rectangles") and len(J["rectangles"]) == len(cover):
            fidx = {frozenset(f): i for i, f in enumerate(K)}
            first = [fidx[frozenset(x // nv for x in sig)] for sig in product]
            second = [fidx[frozenset(x % nv for x in sig)] for sig in product]
            star_of = {}
            for r in (tuple(x) for x in J["rectangles"]):
                star_of[r] = {f for f in range(nfac)
                              if r[0] in K[first[f]] and r[1] in K[second[f]]}
            remaining = list(star_of)
            used = set()
            mismatched = 0
            for k_ in range(len(cover)):
                got = {f[0] for f in cover[k_][2]}
                cands = [r for r in remaining if got <= star_of[r]]
                if not cands:
                    worst = min(remaining, key=lambda r: len(got - star_of[r]))
                    R.err(f"domain {k_}: NOT contained in any claimed "
                          f"star(v) x star(w) rectangle (best match {worst} "
                          f"still leaves {len(got - star_of[worst])} facets "
                          f"outside)")
                else:
                    r = cands[0]
                    remaining.remove(r)
                    if r != tuple(J["rectangles"][k_]):
                        mismatched += 1
                used |= got
            if mismatched and not R.errors:
                R.note(f"{mismatched} domains appear in a different order than "
                       f"the (sorted) rectangles array, but each is contained "
                       f"in its claimed star(v) x star(w)")
            if len(used) < sum(len(c[2]) for c in cover) and not R.errors:
                R.note("cover has overlapping domains (not a partition)")

    if has_plan:
        plans = parse_planners(os.path.join(d, "planners.txt"), nv)
        hdr_lens = []
        for idx, size, maps, hdr_n in plans:
            if not maps:
                R.err(f"domain {idx}: no maps")
                continue
            hdr_lens.append(len(maps) - 1)
            if hdr_n is not None and hdr_n != len(maps):
                R.err(f"domain {idx}: planners.txt says 'reduced chain: "
                      f"{hdr_n} maps' but prints {len(maps)}")
            sigma_list = None
            if has_cover:
                # match by domain index
                domfacets = None
                for cidx, csize, cfacs in cover:
                    if cidx == idx:
                        domfacets = [f[0] for f in cfacs]
                if domfacets is None:
                    R.err(f"domain {idx}: in planners.txt but not in cover.txt")
                    continue
                if len(domfacets) != size:
                    R.err(f"domain {idx}: planners says {size} facets, "
                          f"cover says {len(domfacets)}")
                domverts = set()
                for fid in domfacets:
                    domverts |= set(product[fid])
                for mi, A in enumerate(maps):
                    mapverts = set(A.keys())
                    if mapverts != domverts:
                        extra = sorted(mapverts - domverts)[:6]
                        absent = sorted(domverts - mapverts)[:6]
                        R.err(f"domain {idx} map {mi}: 'map domain' "
                              f"(non-@ vertices, {len(mapverts)}) != vertex "
                              f"set of the domain's facets from cover.txt "
                              f"({len(domverts)}); extra {extra}, "
                              f"missing {absent}")
                sigma_list = [product[f] for f in domfacets]
                # facets that some map is not even defined on
                undef = []
                for fid in domfacets:
                    for g in product[fid]:
                        if any(g not in A for A in maps):
                            undef.append(fid)
                            break
                if undef:
                    R.err(f"domain {idx}: some map is undefined (prints '@') on "
                          f"{len(undef)} of the domain's facets "
                          f"(e.g. facet {undef[0]}); those facets cannot be "
                          f"covered by this planner")
                    sigma_list = [product[f] for f in domfacets
                                  if f not in set(undef)]
            else:
                sigma_list = product

            # D1. every map is a simplicial map J -> K
            for mi, A in enumerate(maps):
                bad = [s for s in sigma_list if not map_simplicial(A, s, Kfaces)]
                if bad:
                    R.err(f"domain {idx} map {mi}: not simplicial "
                          f"({len(bad)} facets, e.g. {bad[0]})")
                    break

            # D2. chain starts at pi_1, ends at pi_2
            first, last = maps[0], maps[-1]
            bad1 = [g for g in first if first[g] != g // nv]
            bad2 = [g for g in last if last[g] != g % nv]
            if bad1:
                R.err(f"domain {idx}: map 0 != pi_1 on {len(bad1)} vertices "
                      f"(e.g. grid {bad1[0]} -> {first[bad1[0]]}, "
                      f"expected {bad1[0]//nv})")
            if bad2:
                R.err(f"domain {idx}: last map != pi_2 on {len(bad2)} vertices "
                      f"(e.g. grid {bad2[0]} -> {last[bad2[0]]}, "
                      f"expected {bad2[0]%nv})")

            # D3. consecutive maps contiguous
            for mi in range(len(maps) - 1):
                A, B = maps[mi], maps[mi + 1]
                bad = [s for s in sigma_list if not contiguity(A, B, s, Kfaces)]
                if bad:
                    R.err(f"domain {idx}: maps {mi},{mi+1} NOT contiguous "
                          f"({len(bad)} of {len(sigma_list)} facets fail, "
                          f"e.g. facet {bad[0]} -> "
                          f"{sorted({A[v] for v in bad[0]})} u "
                          f"{sorted({B[v] for v in bad[0]})})")
                    break

            # chain length convention: #maps - 1
            R.stats.setdefault("chain_lengths", []).append(len(maps) - 1)

    # ---- E. summary.json cross-checks
    if "domains" in J and J["domains"]:
        doms = J["domains"]
        sizes = [len(x) for x in doms]
        uni = set()
        for x in doms:
            uni |= set(x)
        if "domain_sizes" in J and J["domain_sizes"] != sizes:
            R.err(f"summary domain_sizes {J['domain_sizes']} != actual {sizes}")
        if J.get("n_domains") not in (None, len(doms)):
            R.err(f"summary n_domains {J['n_domains']} != {len(doms)}")
        if J.get("coverage") is not None and J["coverage"] != len(uni):
            R.err(f"summary coverage {J['coverage']} != {len(uni)} facets in "
                  f"the union of the listed domains")
        if not has_cover:
            R.stats["covered"] = len(uni)
            R.stats["n_domains"] = len(doms)
            if len(uni) < nfac:
                R.err(f"cover INCOMPLETE: {len(uni)} of {nfac} facets covered")
        if has_cover:
            cov_ids = {cidx: sorted(f[0] for f in cfacs)
                       for cidx, csize, cfacs in cover}
            for k_, dl in enumerate(doms):
                if k_ in cov_ids and sorted(dl) != cov_ids[k_]:
                    R.err(f"summary.json domains[{k_}] != the facet ids of "
                          f"domain {k_} in cover.txt")
        if J.get("chain_lengths") not in (None,) and has_plan:
            if J["chain_lengths"] != hdr_lens:
                R.err(f"summary chain_lengths {J['chain_lengths']} != "
                      f"printed maps-1 {hdr_lens}")
        if J.get("n_verified") not in (None, len(doms)):
            R.err(f"summary n_verified {J['n_verified']} != {len(doms)}")
        if J.get("all_domains_verified") not in (None, True):
            R.err("summary claims all_domains_verified false")
        sc = J.get("sc_strict_bound")
        if sc is not None and sc != len(doms) - 1:
            R.err(f"summary sc_strict_bound {sc} != n_domains-1 "
                  f"{len(doms)-1}")

    # search-log families: chains with no explicit domain
    if "best_chains" in J and J["best_chains"]:
        chains = J["best_chains"]
        claimed = J.get("chain_domain_sizes")
        cov = J.get("coverage")
        uni = set()
        sizes = []
        for ci, ch in enumerate(chains):
            maps = []
            for flat in ch:
                if len(flat) != nv * nv:
                    R.err(f"chain {ci}: map has {len(flat)} entries, "
                          f"expected {nv*nv}")
                    maps = None
                    break
                maps.append({g: v for g, v in enumerate(flat)})
            if not maps:
                continue
            fm = valid_facets_of_chain(maps, product, Kfaces)
            sizes.append(len(fm))
            uni |= set(fm)
            if claimed and ci < len(claimed) and claimed[ci] > len(fm):
                R.err(f"chain {ci}: claims domain of {claimed[ci]} facets but "
                      f"the stored maps are a valid planner on only {len(fm)}")
            for mi, A in enumerate(maps):
                bad = [s for s in product if not map_simplicial(A, s, Kfaces)]
                if bad and claimed is None:
                    break
            b1 = [g for g in maps[0] if maps[0][g] != g // nv]
            b2 = [g for g in maps[-1] if maps[-1][g] != g % nv]
            if b1 or b2:
                R.err(f"chain {ci}: endpoints are not pi_1 / pi_2")
        R.stats["maximal_valid_domain_sizes"] = sizes
        R.stats["union_of_maximal_domains"] = len(uni)
        R.stats["claimed_coverage"] = cov
        if cov is not None and len(uni) < cov:
            R.err(f"claimed coverage {cov} exceeds the facets actually "
                  f"certified by the stored chains ({len(uni)})")
        if cov is not None and len(uni) < nfac:
            R.note(f"partial cover: {len(uni)}/{nfac} facets certified "
                   f"(run reports coverage={cov})")
        elif cov is not None:
            R.note(f"stored chains certify ALL {nfac} facets "
                   f"(run reports coverage={cov})")

    return R


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser(
        "~/Downloads/results")
    verbose = "--verbose" in sys.argv or "-v" in sys.argv
    dirs = sorted(
        os.path.join(root, e) for e in os.listdir(root)
        if os.path.isdir(os.path.join(root, e)))
    results = [validate_dir(d, verbose) for d in dirs]

    npass = sum(1 for r in results if r.ok)
    print(f"\n{'='*78}\nVALIDATION OF {root}\n{'='*78}")
    print(f"{'directory':34s} {'kind':12s} {'verdict':9s} detail")
    print("-" * 78)
    for r in results:
        v = "PASS" if r.ok else "FAIL"
        s = r.stats
        det = []
        if "facets_KxK" in s:
            nd = s.get("n_domains", "?")
            cv = s.get("covered", "?")
            det.append(f"{cv}/{s['facets_KxK']} facets in {nd} domains")
        if "claimed_coverage" in s:
            det.append(f"chains certify {s['union_of_maximal_domains']}/"
                       f"{s['facets_KxK']}, claimed {s['claimed_coverage']}")
        if "maximal_valid_domain_sizes" in s and verbose:
            det.append(f"domsizes {s['maximal_valid_domain_sizes']}")
        print(f"{r.name:34s} {r.kind:12s} {v:9s} {'; '.join(det)}")

    print(f"\n{npass}/{len(results)} directories passed\n")
    for r in results:
        if r.errors or (verbose and r.notes):
            print(f"--- {r.name}  [{r.kind}]")
            for e in r.errors:
                print(f"    ERROR: {e}")
            if verbose:
                for n in r.notes:
                    print(f"    note : {n}")


if __name__ == "__main__":
    main()
