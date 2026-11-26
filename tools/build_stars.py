#!/usr/bin/env python3
"""Pack the HYG star catalogue into stars.js for the game.

Usage: python3 tools/build_stars.py path/to/hygdata_v40.csv.gz > stars.js

Source: HYG v4.0, https://github.com/astronexus/HYG-Database (CC BY-SA 4.0).
Output is a base64 blob so it loads from a <script> tag, including over file://.
Layout (little-endian): uint32 n | float32 pos[n*3] (galactic x,y,z in parsecs) | uint8 rgb[n*3] | uint8 lum[n]
lum byte q decodes as L = 10 ** (q / 20 - 5) solar luminosities.
"""
import base64, csv, gzip, math, struct, sys

D2R = math.pi / 180

def eq2gal(ra_h, dec, d):
    # same rotation as eq2gal() in index.html
    a, dd = ra_h * 15 * D2R, dec * D2R
    an, dn, ln = 192.85948 * D2R, 27.12825 * D2R, 122.93192 * D2R
    sb = math.sin(dd) * math.sin(dn) + math.cos(dd) * math.cos(dn) * math.cos(a - an)
    b = math.asin(sb)
    y = math.cos(dd) * math.sin(a - an)
    x = math.sin(dd) * math.cos(dn) - math.cos(dd) * math.sin(dn) * math.cos(a - an)
    l = ln - math.atan2(y, x)
    return d * math.cos(b) * math.cos(l), d * math.cos(b) * math.sin(l), d * sb

def bv_to_temp(bv):
    # Ballesteros (2012)
    return 4600 * (1 / (0.92 * bv + 1.7) + 1 / (0.92 * bv + 0.62))

def temp_to_rgb(t):
    # blackbody approximation (Tanner Helland), normalised so the brightest channel is 1
    t /= 100
    r = 255 if t <= 66 else 329.698727446 * (t - 60) ** -0.1332047592
    g = 99.4708025861 * math.log(t) - 161.1195681661 if t <= 66 else 288.1221695283 * (t - 60) ** -0.0755148492
    b = 255 if t >= 66 else (0 if t <= 19 else 138.5177312231 * math.log(t - 10) - 305.0447927307)
    c = [min(255, max(0, v)) for v in (r, g, b)]
    m = max(c) or 1
    return [round(v / m * 255) for v in c]

SPECT_BV = {'O': -0.3, 'B': -0.15, 'A': 0.1, 'F': 0.45, 'G': 0.65, 'K': 1.1, 'M': 1.5}

def main(path):
    pos, rgb, lum = [], [], []
    for r in csv.DictReader(gzip.open(path, 'rt')):
        d = float(r['dist'])
        if r['id'] == '0' or d <= 0 or d >= 100000:  # skip Sol (the game draws its own) and stars with no parallax
            continue
        bv = float(r['ci']) if r['ci'] else SPECT_BV.get((r['spect'] or 'G')[:1], 0.65)
        pos.extend(eq2gal(float(r['ra']), float(r['dec']), d))
        rgb.extend(temp_to_rgb(bv_to_temp(max(-0.4, min(2.0, bv)))))
        L = float(r['lum']) if r['lum'] else 1.0
        lum.append(max(0, min(255, round((math.log10(max(L, 1e-5)) + 5) * 20))))
    n = len(lum)
    blob = struct.pack('<I', n) + struct.pack('<%df' % (n * 3), *pos) + bytes(rgb) + bytes(lum)
    sys.stdout.write('// HYG v4.0 star catalogue (astronexus, CC BY-SA 4.0), packed by tools/build_stars.py\n')
    sys.stdout.write('window.HYG_STARS="' + base64.b64encode(blob).decode() + '";\n')
    print(n, 'stars,', len(blob), 'bytes', file=sys.stderr)

if __name__ == '__main__':
    main(sys.argv[1])
