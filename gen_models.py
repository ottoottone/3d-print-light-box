#!/usr/bin/env python3
"""Parametric generator for the Berlin Altbau cable-canopy clamshells.

Pure python (no deps). Writes binary STL for each model:
  models/<name>_left.stl   (x <= 0 half)
  models/<name>_right.stl  (x >= 0 half)
  models/<name>_kong.stl   (optional low-poly King Kong, belongs to right half)
  models/manifest.json
Units: cm. Y axis points UP, canopy hangs down from y=0 (ceiling).
Clamshell split plane is x=0; hinge at the back (z<0), snap latches at the front (z>0).
"""
import json, math, os, struct

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "models")
os.makedirs(OUT, exist_ok=True)
WALL = 0.30
HOLE = 1.4          # ceiling-rod hole in the top plate
PLATE = 0.6         # top plate thickness
TAU = 2 * math.pi


# ---------------------------------------------------------------- helpers
def write_stl(path, tris):
    with open(path, "wb") as f:
        f.write(b"cablebox concept".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for a, b, c in tris:
            ux, uy, uz = b[0]-a[0], b[1]-a[1], b[2]-a[2]
            vx, vy, vz = c[0]-a[0], c[1]-a[1], c[2]-a[2]
            nx, ny, nz = uy*vz-uz*vy, uz*vx-ux*vz, ux*vy-uy*vx
            l = math.sqrt(nx*nx+ny*ny+nz*nz) or 1.0
            f.write(struct.pack("<3f", nx/l, ny/l, nz/l))
            for p in (a, b, c):
                f.write(struct.pack("<3f", *p))
            f.write(b"\0\0")


def smoothstep(a, b, x):
    t = max(0.0, min(1.0, (x-a)/(b-a)))
    return t*t*(3-2*t)


def wrap(a):
    return (a+math.pi) % TAU - math.pi


def densify(pts, step=0.5):
    out = [pts[0]]
    for p, q in zip(pts, pts[1:]):
        dd = q[0]-p[0]
        n = max(1, int(abs(dd)/step))
        for k in range(1, n):
            t = k/n
            out.append((p[0]+dd*t, p[1]+(q[1]-p[1])*t, q[2] if q[2] == p[2] else p[2]))
        out.append(q)
    return out


def shell(profile, rad, th0, th1, nu):
    """profile: [(depth, r, plate_flag)], rad(theta, depth, r)->outer radius."""
    thetas = [th0 + (th1-th0)*j/nu for j in range(nu+1)]
    rings = []
    for d, r, plate in profile:
        row = []
        for th in thetas:
            ro = rad(th, d, r)
            ri = HOLE if plate else max(0.55, ro-WALL)
            if plate:
                ri = min(ri, ro-0.3)
            row.append((ro, ri, th))
        rings.append((d, row))
    T = []

    def P(r, th, d):
        return (r*math.cos(th), -d, r*math.sin(th))
    for i in range(len(rings)-1):
        d0, r0 = rings[i]
        d1, r1 = rings[i+1]
        for j in range(nu):
            a = P(r0[j][0], r0[j][2], d0); b = P(r0[j+1][0], r0[j+1][2], d0)
            c = P(r1[j+1][0], r1[j+1][2], d1); e = P(r1[j][0], r1[j][2], d1)
            T += [(a, b, c), (a, c, e)]
            a = P(r0[j][1], r0[j][2], d0); b = P(r0[j+1][1], r0[j+1][2], d0)
            c = P(r1[j+1][1], r1[j+1][2], d1); e = P(r1[j][1], r1[j][2], d1)
            T += [(a, c, b), (a, e, c)]
    # seam caps (flat walls at the split plane)
    for side in (0, nu):
        for i in range(len(rings)-1):
            d0, r0 = rings[i]
            d1, r1 = rings[i+1]
            o0 = P(r0[side][0], r0[side][2], d0); i0 = P(r0[side][1], r0[side][2], d0)
            o1 = P(r1[side][0], r1[side][2], d1); i1 = P(r1[side][1], r1[side][2], d1)
            T += [(o0, i0, i1), (o0, i1, o1)] if side == 0 else [(o0, i1, i0), (o0, o1, i1)]
    # rim caps top & bottom
    for idx, flip in ((0, False), (len(rings)-1, True)):
        d, r = rings[idx]
        for j in range(nu):
            o0 = P(r[j][0], r[j][2], d); o1 = P(r[j+1][0], r[j+1][2], d)
            i0 = P(r[j][1], r[j][2], d); i1 = P(r[j+1][1], r[j+1][2], d)
            T += [(o0, i1, i0), (o0, o1, i1)] if not flip else [(o0, i0, i1), (o0, i1, o1)]
    return T


# --- small solids for hinge knuckles / latches / king kong
def box(c, s):
    cx, cy, cz = c; sx, sy, sz = (v/2 for v in s)
    v = [(cx+x*sx, cy+y*sy, cz+z*sz) for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]
    f = [(0,1,3,2),(4,6,7,5),(0,4,5,1),(2,3,7,6),(0,2,6,4),(1,5,7,3)]
    T = []
    for a, b, c2, d in f:
        T += [(v[a], v[b], v[c2]), (v[a], v[c2], v[d])]
    return T


def cylinder(cx, cy, cz, r, h, n=14):
    T = []
    y0, y1 = cy-h/2, cy+h/2
    for k in range(n):
        a0, a1 = TAU*k/n, TAU*(k+1)/n
        p0 = (cx+r*math.cos(a0), y0, cz+r*math.sin(a0)); p1 = (cx+r*math.cos(a1), y0, cz+r*math.sin(a1))
        q0 = (p0[0], y1, p0[2]); q1 = (p1[0], y1, p1[2])
        T += [(p0, p1, q1), (p0, q1, q0), ((cx, y1, cz), q0, q1), ((cx, y0, cz), p1, p0)]
    return T


def hardware(rad_back, height, rmax, side):
    """hinge knuckles (both halves, alternating) + snap latches at the front seam."""
    T = []
    zh = -rmax
    n = 5
    span = height*0.62
    y_start = -height*0.16
    seg = span/n
    for k in range(n):
        if (k % 2 == 0) == (side == "left"):
            yc = y_start - seg*(k+0.5)
            T += cylinder(0.0, yc, zh-0.1, 0.42, seg*0.96)
            T += box((0.0 + (-0.5 if side == "left" else 0.5), yc, zh+0.1), (1.0, seg*0.96, 0.5))
    return T


def latches(rad_front, height, side):
    T = []
    for f in (0.2, 0.52, 0.8):
        d = height*f
        r = rad_front(d)
        z = r-0.55
        if side == "left":      # cantilever hook reaching over the seam
            T += box((0.55, -d, z), (1.1, 1.3, 0.28))
            T += box((1.05, -d, z-0.1), (0.3, 1.0, 0.5))
        else:                   # catch pockets
            T += box((0.4, -d+0.85, z-0.05), (0.8, 0.28, 0.6))
            T += box((0.4, -d-0.85, z-0.05), (0.8, 0.28, 0.6))
    return T


# --- low-poly king kong ---------------------------------------------------
def icosphere():
    t = (1+math.sqrt(5))/2
    v = [(-1,t,0),(1,t,0),(-1,-t,0),(1,-t,0),(0,-1,t),(0,1,t),(0,-1,-t),(0,1,-t),(t,0,-1),(t,0,1),(-t,0,-1),(-t,0,1)]
    v = [tuple(c/math.sqrt(x*x+y*y+z*z) for c in (x, y, z)) for x, y, z in v]
    f = [(0,11,5),(0,5,1),(0,1,7),(0,7,10),(0,10,11),(1,5,9),(5,11,4),(11,10,2),(10,7,6),(7,1,8),
         (3,9,4),(3,4,2),(3,2,6),(3,6,8),(3,8,9),(4,9,5),(2,4,11),(6,2,10),(8,6,7),(9,8,1)]
    return v, f


ICO = icosphere()


def ellipsoid(c, radii, axis=None, tilt=(0, 0, 0)):
    """faceted ellipsoid; radii=(rx,ry,rz) in local frame, rotated by euler tilt (x,y,z)."""
    v, f = ICO
    rx, ry, rz = radii
    ax, ay, az = tilt
    def rot(p):
        x, y, z = p
        y, z = y*math.cos(ax)-z*math.sin(ax), y*math.sin(ax)+z*math.cos(ax)
        x, z = x*math.cos(ay)+z*math.sin(ay), -x*math.sin(ay)+z*math.cos(ay)
        x, y = x*math.cos(az)-y*math.sin(az), x*math.sin(az)+y*math.cos(az)
        return x, y, z
    pts = []
    for x, y, z in v:
        px, py, pz = rot((x*rx, y*ry, z*rz))
        pts.append((c[0]+px, c[1]+py, c[2]+pz))
    return [(pts[a], pts[b], pts[c2]) for a, b, c2 in f]


def limb(p0, p1, r0, r1, n=3):
    """chain of ellipsoids between two points (tapered, faceted)."""
    T = []
    dx, dy, dz = (p1[i]-p0[i] for i in range(3))
    L = math.sqrt(dx*dx+dy*dy+dz*dz)
    # orient ellipsoid long axis (local y) along segment
    ay = math.atan2(dx, dz) if (dx or dz) else 0
    ax = -math.asin(dy/L) + math.pi/2 if L else 0
    for k in range(n):
        t = (k+0.5)/n
        c = tuple(p0[i]+(p1[i]-p0[i])*t for i in range(3))
        r = r0+(r1-r0)*t
        T += ellipsoid(c, (r, L/n*0.75, r), tilt=(0, 0, 0)) if False else _oriented(c, r, L/n*0.78, (dx, dy, dz))
    return T


def _oriented(c, r, hl, axis):
    v, f = ICO
    ax = [a/(math.sqrt(sum(b*b for b in axis)) or 1) for a in axis]
    # build orthonormal basis with ax as local Y
    ref = (1, 0, 0) if abs(ax[0]) < 0.9 else (0, 0, 1)
    ux = (ax[1]*ref[2]-ax[2]*ref[1], ax[2]*ref[0]-ax[0]*ref[2], ax[0]*ref[1]-ax[1]*ref[0])
    l = math.sqrt(sum(b*b for b in ux)); ux = tuple(b/l for b in ux)
    uz = (ax[1]*ux[2]-ax[2]*ux[1], ax[2]*ux[0]-ax[0]*ux[2], ax[0]*ux[1]-ax[1]*ux[0])
    pts = []
    for x, y, z in v:
        lx, ly, lz = x*r, y*hl, z*r
        pts.append(tuple(c[i]+ux[i]*lx+ax[i]*ly+uz[i]*lz for i in range(3)))
    return [(pts[a], pts[b], pts[c2]) for a, b, c2 in f]


def kong(origin, scale=1.0, hand_x=-4.0):
    """Low-poly gorilla facing +z (camera). Left side (-x) touches the tower; left hand grips the front face."""
    T = []
    S = scale
    def E(c, r, tilt=(0, 0, 0)):
        T.extend(ellipsoid((c[0]*S, c[1]*S, c[2]*S), (r[0]*S, r[1]*S, r[2]*S), tilt=tilt))
    def L(p0, p1, r0, r1, n=3):
        T.extend(limb(tuple(c*S for c in p0), tuple(c*S for c in p1), r0*S, r1*S, n))
    # barrel torso, broad shoulders, pelvis
    E((0.0, -0.3, 0.0), (3.1, 3.9, 2.7))
    E((0.1, 2.7, 0.3), (4.2, 2.3, 2.8), tilt=(0.1, 0, 0.05))
    E((0.2, -3.4, 0.0), (2.7, 1.9, 2.4))
    # head turned to camera: skull, heavy brow, muzzle, open roaring jaw, crest
    E((0.5, 5.9, 0.9), (1.9, 1.9, 1.8))
    E((0.5, 6.5, 2.2), (1.7, 0.55, 1.0))
    E((0.5, 5.3, 2.6), (1.25, 1.05, 1.1))
    E((0.5, 4.3, 2.4), (1.05, 0.4, 1.0), tilt=(-0.25, 0, 0))
    E((0.5, 7.4, 0.4), (0.9, 0.9, 1.1))
    E((-1.9, 5.9, 0.8), (0.45, 0.7, 0.5)); E((2.9, 5.9, 0.8), (0.45, 0.7, 0.5))   # ears
    # left arm (near the tower): reaches round onto the front face
    L((-3.4, 3.1, 0.5), (-4.6, 2.2, 2.6), 1.35, 1.15, 3)
    L((-4.6, 2.2, 2.6), (hand_x, 3.9, 3.5), 1.15, 1.0, 3)
    E((hand_x-0.2, 4.3, 3.6), (1.15, 1.0, 0.9))
    # right arm: raised and flexed, fist in the air
    L((3.6, 3.0, 0.4), (5.9, 4.4, 1.0), 1.35, 1.15, 3)
    L((5.9, 4.4, 1.0), (6.0, 7.2, 1.8), 1.15, 1.0, 3)
    E((6.0, 7.8, 1.9), (1.2, 1.2, 1.1))
    # legs: left foot braced on the tower, right leg dangling
    L((-1.2, -3.6, 0.8), (-3.6, -5.8, 2.5), 1.7, 1.35, 3)
    L((-3.6, -5.8, 2.5), (hand_x-0.1, -8.0, 3.6), 1.35, 1.0, 3)
    E((hand_x-0.3, -8.4, 3.8), (1.2, 0.8, 1.4))
    L((1.6, -3.6, 0.4), (3.2, -6.0, 1.2), 1.7, 1.35, 3)
    L((3.2, -6.0, 1.2), (3.6, -8.6, 1.4), 1.35, 1.0, 3)
    E((3.7, -9.0, 1.9), (1.3, 0.8, 1.5))
    ox, oy, oz = origin
    return [tuple(tuple(p[i]+(ox, oy, oz)[i] for i in range(3)) for p in tri) for tri in T]


# ---------------------------------------------------------------- models
def mk_profile(top_r, body):
    """top plate + user body points; body = [(depth, r), ...] starting at depth PLATE."""
    pts = [(0.0, top_r, True), (PLATE, top_r, True), (PLATE, top_r, False)]
    pts += [(d, r, False) for d, r in body]
    return pts


def superellipse(th, r, n=10):
    c, s = abs(math.cos(th)), abs(math.sin(th))
    return r/((c**n+s**n)**(1.0/n))


def polygon(th, r, N):
    seg = TAU/N
    a = (th % seg)-seg/2
    return r*math.cos(seg/2)/math.cos(a)


def model_kong_tower(H=35.0):
    body = [(2.0, 6.8), (2.0, 6.4), (21.0, 6.4), (21.0, 5.5), (24.5, 5.5), (24.5, 4.5), (27.2, 4.5),
            (27.2, 3.5), (29.2, 3.5), (29.2, 2.6), (30.6, 2.6), (30.6, 1.7), (H, 0.95)]
    prof = densify(mk_profile(6.8, [(PLATE, 6.8)] + body), 0.6)

    def rad(th, d, r):
        base = superellipse(th, r, 10)
        if d > 2.0 and d < 30.6:
            fl = 0.5+0.5*math.cos(30*th)       # pilaster fluting (30 over the circle)
            base *= 1.0 - 0.012*fl**2
        return base
    return dict(name="kong_tower", title="King Kong Art Deco Tower", height=H, profile=prof, rad=rad,
                nu=120, kong=dict(origin=(6.4+3.4, -11.0, 3.1), scale=1.0, hand_x=-4.0),
                crease=0.5, lamp=False, outer="13 cm", inner="~11.8 cm", flat=False)


def model_fernsehturm(H=35.0):
    yc, R = 22.0, 6.6
    a0 = math.asin(2.3/R)
    pts = [(PLATE, 5.2)]
    pts += [(15.8, 2.3)]
    n = 9
    a_end = math.pi-math.asin(1.5/R)
    sph = []
    for k in range(n+1):
        a = a0+(a_end-a0)*k/n
        sph.append((yc-R*math.cos(a), R*math.sin(a)))
    pts += sph[1:]
    pts += [(H, 0.95)]
    prof = [(0.0, 7.0, True), (PLATE, 7.0, True), (PLATE, 7.0, False), (PLATE+0.5, 5.2, False)]
    prof += [(d, r, False) for d, r in pts[1:]]
    prof_d = []
    for p in densify([(a, b, False) for a, b, _ in prof], 0.7):
        prof_d.append(p)
    # keep plate flags
    prof_d = [(d, r, (d <= PLATE+1e-9 and i < 2)) for i, (d, r, _) in enumerate(prof_d)]
    prof_d[0] = (0.0, 7.0, True); prof_d[1] = (PLATE, 7.0, True) if len(prof_d) > 1 else prof_d[1]
    sph_lo, sph_hi = sph[0][0], sph[-1][0]

    def rad(th, d, r):
        if sph_lo-0.01 <= d <= sph_hi+0.01 and r > 1.55:
            return polygon(th, r, 16)
        if d > PLATE+0.5:
            return polygon(th, r, 64)
        return r
    return dict(name="fernsehturm_kong", title="King Kong x Berlin Fernsehturm", height=H, profile=prof_d, rad=rad,
                nu=128, kong=dict(origin=(8.3, -yc-1.6, 1.0), scale=1.0, hand_x=-4.0),
                crease=0.45, lamp=False, outer="13.2 cm sphere", inner="~12.4 cm sphere", flat=False,
                sphere=(sph_lo, sph_hi))


def model_capsule(H=30.0):
    body = [(26.5, 6.0)]
    for k in range(1, 13):
        a = (math.pi/2)*k/12
        body.append((26.5+(H-26.5)*math.sin(a), 1.0+5.0*math.cos(a)))
    prof = densify(mk_profile(6.0, [(PLATE, 6.0)]+body), 0.45)

    def rad(th, d, r):
        fade = smoothstep(PLATE, 2.0, d)*(1-smoothstep(H-2.8, H-0.4, d))
        g = ((1+math.cos(60*th))/2)**6
        return r-0.14*g*fade
    return dict(name="reeded_capsule", title="Micro-Reeded Capsule", height=H, profile=prof, rad=rad,
                nu=300, kong=None, crease=0.6, lamp=True, outer="12 cm", inner="11.4 cm", flat=False)


def model_fold(H=30.0):
    body = [(25.5, 6.0)]
    for k in range(1, 15):
        t = k/14
        e = t*t*(3-2*t)*0.55+t*0.45
        body.append((25.5+(H-25.5)*t, 6.0+(1.1-6.0)*e))
    prof = densify(mk_profile(6.0, [(PLATE, 6.0)]+body), 0.5)

    def rad(th, d, r):
        fade = smoothstep(PLATE, 3.0, d)
        t0 = 0.55+0.05*d
        dt = wrap(th-t0)
        groove = math.exp(-(dt/0.17)**2)
        ridge = math.exp(-((dt-0.30)/0.16)**2)
        return r-(0.85*groove-0.22*ridge)*fade*(r/6.0)
    return dict(name="single_fold", title="Single-Fold Column", height=H, profile=prof, rad=rad,
                nu=140, kong=None, crease=0.7, lamp=True, outer="12 cm", inner="11.4 cm", flat=False)


def model_rings(H=30.0):
    R = [6.0, 6.0, 5.95, 5.85, 5.6, 5.1, 4.3]
    gap, ch = 0.25, 0.35
    h = (H-PLATE-gap*6)/7
    body = []
    d = PLATE
    for i, r in enumerate(R):
        d1 = d+h
        body += [(d, r-ch), (d+ch, r), (d1-ch, r), (d1, r-ch)]
        if i < 6:
            body += [(d1, r-0.5), (d1+gap, R[i+1]-0.5)]
            d = d1+gap
        else:
            body += [(H, 1.1)]
    body[0] = (PLATE, 6.0)
    prof = [(0.0, 6.0, True), (PLATE, 6.0, True), (PLATE, 6.0, False)]+[(a, b, False) for a, b in body[1:]]
    prof = densify(prof, 0.5)

    def rad(th, d, r):
        return r
    return dict(name="ring_stack", title="Chamfered Ring Stack", height=H, profile=prof, rad=rad,
                nu=96, kong=None, crease=0.35, lamp=True, outer="12 cm", inner="11.4 cm", flat=False)


MODELS = [model_kong_tower, model_fernsehturm, model_capsule, model_fold, model_rings]


def build(m):
    H = m["height"]; rad = m["rad"]; prof = m["profile"]; nu = m["nu"]
    # outer radius at back seam (theta=-pi/2) / front seam (pi/2) vs depth
    def back_r(d):
        best = None
        for (dd, r, pl) in prof:
            if best is None or abs(dd-d) < abs(best[0]-d):
                best = (dd, r, pl)
        return rad(-math.pi/2, best[0], best[1])
    def front_r(d):
        best = None
        for (dd, r, pl) in prof:
            if best is None or abs(dd-d) < abs(best[0]-d):
                best = (dd, r, pl)
        return rad(math.pi/2, best[0], best[1])
    rmax = max(rad(-math.pi/2, d, r) for d, r, p in prof)
    right = shell(prof, rad, -math.pi/2, math.pi/2, nu)
    left = shell(prof, rad, math.pi/2, 3*math.pi/2, nu)
    right += hardware(back_r, H, rmax, "right")+latches(front_r, H, "right")
    left += hardware(back_r, H, rmax, "left")+latches(front_r, H, "left")
    write_stl(os.path.join(OUT, m["name"]+"_right.stl"), right)
    write_stl(os.path.join(OUT, m["name"]+"_left.stl"), left)
    info = {k: m[k] for k in ("name", "title", "height", "crease", "lamp", "outer", "inner")}
    info["hinge_z"] = -rmax
    info["tris"] = len(left)+len(right)
    if m["kong"]:
        k = m["kong"]
        kt = kong(k["origin"], k["scale"], k["hand_x"])
        write_stl(os.path.join(OUT, m["name"]+"_kong.stl"), kt)
        info["kong"] = True
        info["tris"] += len(kt)
    return info


if __name__ == "__main__":
    manifest = {}
    for fn in MODELS:
        info = build(fn())
        manifest[info["name"]] = info
        print(info["name"], info["tris"], "triangles")
    with open(os.path.join(OUT, "manifest.json"), "w") as f:
        json.dump(manifest, f, indent=1)
