#!/usr/bin/env python3
"""Pack the 2MASS Redshift Survey into galaxies.js for the game.

Usage: python3 tools/build_galaxies.py data/2mrs_1175_done.dat > galaxies.js

Source: 2MRS v2.4, Huchra et al. 2012, ApJS 199, 26 (http://tdc-www.harvard.edu/2mrs/).

Three corrections turn the raw survey into a map that doesn't give away where home is:
1. Fingers of God. Distances come from redshift (d = cz / H0), and galaxies orbiting inside a group
   get smeared into long streaks pointing at Earth. Members of the named clusters are pulled back to the
   cluster distance; smaller groups (friends-of-friends) are pulled back to their mean distance.
2. Flux limit. Far away the survey only sees the brightest galaxies, so raw density peaks at home.
   Beyond the distance where the survey stops seeing L* galaxies, each real galaxy gets a count of
   companions to add (the game scatters them around it), so L*-and-brighter density is even everywhere.
   The game draws a random share of those from any distance and the rest, plus the dwarfs, near the camera.

Output layout (little-endian), same as stars.js plus one array:
uint32 n | float32 pos[n*3] (galactic x,y,z in Mpc) | uint8 rgb[n*3] | uint8 lum[n] | uint8 companions[n]
lum = 10 ** (q / 40 - 3) relative to an L* galaxy.
Also writes window.MRS_KNOTS = [[x, y, z, weight], ...], the densest real spots (see step 3).
"""
import base64, math, random, struct, sys
from collections import defaultdict

H0 = 70.0
D_MIN, D_MAX = 2.9, 320.0  # nearer than ~3 Mpc redshift distances are meaningless; the Local Group has its own layer
K_LIM = 11.75  # 2MRS completeness limit (K_s, extinction corrected)
MSTAR_K = -24.2  # K-band absolute magnitude of an L* galaxy
COMP_FLOOR = 1.0  # companions stand in for missed galaxies brighter than this (in L*)
MAX_COMP = 40
LINK_MPC, LINK_KMS = 0.6, 450  # friends-of-friends linking lengths
KNOT_CELL, KNOT_SEP, MAX_KNOTS = 8.0, 22.0, 140  # knot finder: grid cell, minimum spacing, how many

# id: (l, b, distance Mpc as in index.html CLUSTERS, projected radius Mpc, velocity dispersion km/s)
CLUSTERS = {
    'virgo': (283.8, 74.5, 16.5, 2.2, 700), 'fornax': (236.7, -53.6, 19.3, 1.0, 370),
    'centaurus': (302.4, 21.6, 45, 1.5, 900), 'hydra': (269.6, 26.5, 50, 1.5, 700),
    'norma': (325.3, -7, 65, 1.5, 900), 'leo': (234, 73, 90, 1.5, 800),
    'coma': (58.1, 88, 100, 2.5, 1000), 'hercules': (31, 44, 160, 2.0, 750),
    'eridanus': (218, -55, 23, 1.2, 250),
}

def unit(l, b):
    l, b = math.radians(l), math.radians(b)
    return (math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b))

def ang(u, w):
    return math.acos(max(-1.0, min(1.0, u[0] * w[0] + u[1] * w[1] + u[2] * w[2])))

def e1(x):
    # exponential integral E1, series for small x, continued fraction otherwise
    if x < 1:
        s, t = 0.0, 1.0
        for k in range(1, 40):
            t *= -x / k
            s += t / k
        return -0.5772156649 - math.log(x) - s
    t = x + 101
    for i in range(50, 0, -1):
        t = x + 2 * i - 1 - i * i / t
    return math.exp(-x) / t

def l_min(d):
    # faintest galaxy (in L*) the survey detects at distance d Mpc
    return 10 ** (-0.4 * (K_LIM - 5 * math.log10(d * 1e5) - MSTAR_K))

def col(t):
    # early types (E, S0) warm, spirals and irregulars blue-white, unknown in between; matches gcol() in index.html
    if t <= 0: return (255, 222, 178)
    if t <= 20: return (196, 220, 255)
    return (225, 225, 235)

class DSU:
    def __init__(s, n): s.p = list(range(n))
    def find(s, a):
        while s.p[a] != a:
            s.p[a] = s.p[s.p[a]]; a = s.p[a]
        return a
    def union(s, a, b): s.p[s.find(a)] = s.find(b)

def main(path):
    rnd = random.Random(20261103)
    cl = {k: (unit(l, b), d, r, s) for k, (l, b, d, r, s) in CLUSTERS.items()}
    gals = []  # [u, v, kc, type, fixed distance or None]
    for line in open(path):
        if line.startswith('#'):
            continue
        f = line.split()
        v = float(f[24])
        if not D_MIN < v / H0 < D_MAX:
            continue
        try:
            t = int(f[22][:2])
        except ValueError:
            t = 98
        gals.append([unit(float(f[3]), float(f[4])), v, float(f[5]), t, None])

    # 1a. named clusters
    members = defaultdict(int)
    for g in gals:
        for k, (cu, cd, cr, cs) in cl.items():
            if ang(g[0], cu) * cd < cr and abs(g[1] / H0 - cd) < 2.5 * cs / H0:
                g[4] = cd + rnd.gauss(0, cr * 0.5); members[k] += 1
                break

    # 1b. friends-of-friends groups among the rest; grid on direction (~7 deg cells) and velocity
    free = [i for i, g in enumerate(gals) if g[4] is None]
    cell = defaultdict(list)
    key = lambda u, v: (int(u[0] / 0.12 + 50), int(u[1] / 0.12 + 50), int(u[2] / 0.12 + 50), int(v / LINK_KMS))
    for i in free:
        cell[key(gals[i][0], gals[i][1])].append(i)
    dsu = DSU(len(gals))
    for i in free:
        u, v = gals[i][0], gals[i][1]; k = key(u, v)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for dv in (-1, 0, 1):
                        for j in cell.get((k[0] + dx, k[1] + dy, k[2] + dz, k[3] + dv), ()):
                            if j <= i: continue
                            w, vj = gals[j][0], gals[j][1]
                            if abs(v - vj) < LINK_KMS and ang(u, w) * (v + vj) / (2 * H0) < LINK_MPC:
                                dsu.union(i, j)
    groups = defaultdict(list)
    for i in free:
        groups[dsu.find(i)].append(i)
    ngroups = grouped = 0
    for g in groups.values():
        if len(g) < 3: continue
        ngroups += 1; grouped += len(g)
        dm = sum(gals[i][1] for i in g) / len(g) / H0
        c = [sum(gals[i][0][k] for i in g) for k in range(3)]; cn = math.sqrt(sum(x * x for x in c))
        rad = max(ang(gals[i][0], [x / cn for x in c]) for i in g) * dm  # projected size of the group
        for i in g:
            gals[i][4] = dm + rnd.gauss(0, max(0.2, rad * 0.5))

    # 2. count companions, pack
    e_floor = e1(COMP_FLOOR)
    pos, rgb, lum, comp, Ls = [], [], [], [], []
    for u, v, kc, t, dfix in gals:
        d = dfix if dfix is not None else v / H0
        L = 10 ** (-0.4 * (kc - 5 * math.log10(v / H0 * 1e5) - MSTAR_K))  # luminosity from the redshift distance
        lm = l_min(v / H0)
        expect = e_floor / e1(lm) - 1 if lm > COMP_FLOOR and L >= COMP_FLOOR else 0.0  # galaxies above the floor the survey missed, per detected one
        k = int(expect) + (1 if rnd.random() < expect - int(expect) else 0)
        pos.extend(c * d for c in u)
        rgb.extend(col(t))
        lum.append(max(0, min(255, round((math.log10(max(L, 1e-3)) + 3) * 40))))
        comp.append(min(MAX_COMP, k)); Ls.append(L)
    n = len(lum)
    blob = struct.pack('<I', n) + struct.pack('<%df' % (n * 3), *pos) + bytes(rgb) + bytes(lum) + bytes(comp)
    sys.stdout.write('// 2MASS Redshift Survey v2.4 (Huchra et al. 2012), packed by tools/build_galaxies.py\n')
    sys.stdout.write('window.MRS_GALAXIES="' + base64.b64encode(blob).decode() + '";\n')
    print('%d galaxies (%d of L* and brighter), %d companions, %d bytes; %d FoF groups holding %d galaxies; cluster members: %s'
          % (n, sum(L >= COMP_FLOOR for L in Ls), sum(comp), len(blob), ngroups, grouped, dict(members)), file=sys.stderr)
    # density check per 40 Mpc shell: L* and brighter (real + companions) should be roughly flat
    lstar = defaultdict(int)
    for i in range(n):
        lstar[int(math.sqrt(sum(pos[i * 3 + k] ** 2 for k in range(3))) // 40)] += (Ls[i] >= COMP_FLOOR) + comp[i]
    vol = lambda s: 4 / 3 * math.pi * ((s * 40 + 40) ** 3 - (s * 40) ** 3) / 1e5
    print('per 1e5 Mpc^3, >= L*:', {s * 40: round(c / vol(s), 1) for s, c in sorted(lstar.items())}, file=sys.stderr)

    # 3. knots: the densest spots in the L*-and-brighter map (real + companions, so even with distance), for the
    # game's place names, speed scaling and wormhole drops. Local maxima on an 8 Mpc grid, kept >= KNOT_SEP apart.
    cells = defaultdict(lambda: [0, 0.0, 0.0, 0.0])
    for i in range(n):
        wgt = (Ls[i] >= COMP_FLOOR) + comp[i]
        if not wgt: continue
        p = pos[i * 3:i * 3 + 3]; c = cells[tuple(int(math.floor(x / KNOT_CELL)) for x in p)]
        c[0] += wgt; c[1] += p[0] * wgt; c[2] += p[1] * wgt; c[3] += p[2] * wgt
    peaks = []
    for k, c in cells.items():
        block = [cells.get((k[0] + a, k[1] + b, k[2] + e)) for a in (-1, 0, 1) for b in (-1, 0, 1) for e in (-1, 0, 1)]
        block = [x for x in block if x]
        if c[0] < max(x[0] for x in block): continue
        tot = sum(x[0] for x in block)
        peaks.append((tot, [sum(x[j] for x in block) / tot for j in (1, 2, 3)]))
    peaks.sort(key=lambda t: -t[0])
    named = [tuple(c * d for c in u) for u, d, _, _ in cl.values()]
    knots = []
    for tot, p in peaks:
        r = math.sqrt(sum(x * x for x in p))
        if r < 8 or r > D_MAX - 20 or any(math.dist(p, q) < KNOT_SEP for q in named + [k[:3] for k in knots]): continue
        knots.append(p + [tot])
        if len(knots) == MAX_KNOTS: break
    top = knots[0][3]
    sys.stdout.write('window.MRS_KNOTS=[' + ','.join('[%.2f,%.2f,%.2f,%.2f]' % (x, y, z, 0.35 + 1.4 * math.sqrt(t / top)) for x, y, z, t in knots) + '];\n')
    print('%d knots, weights %d..%d' % (len(knots), knots[-1][3], top), file=sys.stderr)

if __name__ == '__main__':
    assert abs(e1(1) - 0.219384) < 1e-5 and abs(e1(0.1) - 1.822924) < 1e-5 and abs(e1(5) - 0.001148) < 1e-5
    main(sys.argv[1])
