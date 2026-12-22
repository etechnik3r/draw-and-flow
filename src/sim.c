// Rechenkern von Draw & Flow: heiße Schleifen als WebAssembly (SIMD, optional mehrere Threads).
// Bauen: src/build.sh (schreibt die Binärdaten nach index.html). Speicherlayout und Ablauf eines Teilschritts
// legt createSim() in index.html fest; Bälle, Striche und Wind-Geometrie bleiben in JS.
//
// Parallelisierung: run() veröffentlicht eine Phase mit n Arbeitspaketen. Alle Threads inklusive Hauptthread
// holen sich Pakete; der Hauptthread wartet nur auf bereits angefangene. Kommt ein Worker zu spät oder gar
// nicht, erledigt der Hauptthread die Arbeit selbst.
// Paarschleifen laufen über waagerechte Bänder aus Gitterzeilen, erst alle geraden, dann alle ungeraden. Ein Band
// schreibt nur in sich und in die Zeile darunter, zwei Bänder gleicher Farbe berühren sich also nie.
#include <wasm_simd128.h>
#include <stdint.h>
typedef float f32; typedef int32_t i32; typedef uint8_t u8; typedef uint32_t u32; typedef v128_t V;
#define EXP(n) __attribute__((export_name(#n)))
#define INL static inline __attribute__((always_inline))

// ---------- Parameter (von JS gesetzt; Reihenfolge = FKEYS / IKEYS in createSim) ----------
struct {
  f32 h, G, Wpx, vmax, margin, cell, scell, wc;
  f32 HK, rho0, kP, kN, dmax, viscosity, sandDamp, wetFriction, shock;
  f32 grainDens, sandWaterDrag, sandSubFull, sandWaterVisc, sandRho, sandPressF, sandDmax, darcy, sandPushMax;
  f32 creep, repose, rSand, rWater;               // größter Radius eines Sandkorns, mittlerer eines Tropfens
  f32 muS, muK, wallMu0, wallMu1, drag0, drag1;
} F;
struct {
  i32 n, nSand, gCols, gRows, sgCols, sgRows, wCols, wRows, fric, threads;
  f32 *x, *y, *px, *py, *vx, *vy, *r, *im, *rho, *rhoN, *shade, *nw, *swx, *swy, *ax, *ay;   // ax, ay: Ankerpunkt der Ruheerkennung
  u8 *type, *nc, *wet, *rest, *gnd;                         // rest: Bilder in Ruhe, REST = eingerastet; gnd: Auflage
  i32 *pCell, *order, *cellStart; f32 *tmp;                  // tmp: je sortiertem Feld maxP+4 Werte
  f32 *segAx, *segAy, *segBx, *segBy, *segR; i32 *sgStart, *sgIdx; f32 *shelter;
  i32 *list; u8 *nList;                                      // Nachbarliste für Paare mit Sand
  i32 maxP;
} I;
EXP(fptr) void *fptr(void) { return &F; }
EXP(iptr) void *iptr(void) { return &I; }

#define MAXBANDS 256
static i32 bandRow[MAXBANDS + 1], nBands;

// Ruheerkennung (Haftreibung): Ein Korn, das REST Bilder lang innerhalb von F.creep um seinen Anker bleibt, rastet ein.
// Es ist dann unbeweglich, bis ein Nachbar schneller als WAKE px/s wird, Kontakte wegfallen, Wind oder Strömung angreift.
// Einrasten darf nur, was getragen wird: von flachem Boden (Neigung < 35°) oder von einem ruhenden Korn darunter. So ruht
// ein Haufen von unten nach oben; Brücken in einem Trichter haben keine Auflage und brechen weiter ein.
// Schüttwinkel: Liegt ein Korn links oder rechts steiler als F.repose (Tangens) frei, haftet es nicht und rollt ab.
// Runde Körner ohne Drehung verhaken sich sonst zu Türmen mit über 70° Neigung.
// Ohne das zittert ein Haufen endlos: Schwerkraft drückt die Körner ineinander, die Kontakte schieben sie wieder heraus.
#define REST 30
#define WAKE 40.f
enum { SUPP = 1, FLOOR = 2, LEFT = 4, RIGHT = 8, LOOSE = 16 };   // Bits in gnd
#define STEEP(g) (!((g) & FLOOR) && ((g) & (LEFT | RIGHT)) != (LEFT | RIGHT))
#define CARRIED(g) ((g) & (SUPP | FLOOR) && !STEEP(g))
INL f32 fmin_(f32 a, f32 b) { return a < b ? a : b; }
INL i32 clampi(i32 v, i32 hi) { return v < 0 ? 0 : v > hi ? hi : v; }
// e^x für |x| <= 6, Fehler < 0,3 % (nur Gewichtsverhältnis der Schock-Propagation)
INL f32 fexp(f32 x) {
  f32 t = x * 1.44269504f, fl = __builtin_floorf(t), p = t - fl;
  union { i32 i; f32 f; } u; u.i = ((i32)fl + 127) << 23;
  return u.f * (1.f + p * (0.6931472f + p * (0.2402265f + p * (0.0555041f + p * 0.0096181f))));
}

// ---------- Paarwechselwirkungen, skalar (Sand und Sand–Wasser) ----------
INL void sandPress(i32 o, i32 s) {   // Korn als Randpartikel fürs Wasser (Akinci et al. 2012)
  f32 dx = I.x[o] - I.x[s], dy = I.y[o] - I.y[s], d2 = dx * dx + dy * dy;
  if (d2 >= F.HK * F.HK || d2 < 1e-12f) return;
  f32 d = __builtin_sqrtf(d2), q = 1 - d / F.HK, hh = F.h * F.h;
  f32 P = F.kP * (I.rho[o] - F.rho0); if (P < 0) P = 0;
  f32 D = fmin_(hh * (P * q + F.kN * I.rhoN[o] * q * q) * F.sandPressF, F.sandDmax) / d;
  I.x[o] += dx * D; I.y[o] += dy * D;
}
// Harter Kontakt mit Coulomb-Reibung (Macklin et al. 2014)
INL void contact(i32 i, i32 j, int count) {
  f32 *x = I.x, *y = I.y; u8 *type = I.type, *nc = I.nc, *wet = I.wet;
  f32 dx = x[j] - x[i], dy = y[j] - y[i], d2 = dx * dx + dy * dy, R = I.r[i] + I.r[j];
  if (count && d2 < R * R * 1.8f) {
    if (nc[i] < 255) nc[i]++; if (nc[j] < 255) nc[j]++;
    if (!type[j]) wet[i] = 1; if (!type[i]) wet[j] = 1;
  }
  u8 *rest = I.rest; int si = rest[i] >= REST, sj = rest[j] >= REST;
  if (count && type[i] && type[j]) {
    const f32 w = __builtin_fabsf(dx); u8 *g = I.gnd;
    if (dy > -w && dy <= F.repose * w) g[i] |= dx > 0 ? RIGHT : LEFT;      // Nachbar stützt seitlich
    if (-dy > -w && -dy <= F.repose * w) g[j] |= dx > 0 ? LEFT : RIGHT;
    if (d2 < R * R * 1.2f && dy * dy > 0.25f * d2) { if (dy > 0) { if (sj) g[i] |= SUPP; } else if (si) g[j] |= SUPP; }
  }
  if (si && sj) return;
  if ((si || sj) && type[i] == type[j] && d2 < R * R * 1.8f) {   // auch ohne Berührung: ein wegfallendes Korn weckt seine Nachbarn
    const i32 a = si ? j : i;
    if (I.vx[a] * I.vx[a] + I.vy[a] * I.vy[a] > WAKE * WAKE) { rest[i] = rest[j] = 0; si = sj = 0; }
  }
  if (d2 >= R * R || d2 < 1e-12f) return;
  f32 d = __builtin_sqrtf(d2), nx = dx / d, ny = dy / d, pen = R - d, wi = si ? 0 : I.im[i], wj = sj ? 0 : I.im[j];
  if (type[i] != type[j]) {
    // Der Tropfen weicht vollständig aus (Verdrängung). Rückwirkung aufs Korn: Auftrieb + Widerstand in integrate().
    if (!type[i]) { wi = 1; wj = 0; } else { wi = 0; wj = 1; }
    // Porenwasser schrittweise herausdrücken, sonst schießt es mit Weg/h ≈ 1000 px/s heraus
    if (pen > F.sandPushMax) pen = F.sandPushMax;
  } else {
    // Shock Propagation: untere Körner wirken schwerer -> stabile Haufen in einer Iteration. Nur Sand–Sand!
    f32 e = -F.shock * (y[i] - y[j]); e = e > 6 ? 6 : e < -6 ? -6 : e; wi *= fexp(e);
  }
  f32 iw = 1 / (wi + wj); wi *= iw; wj *= iw;
  x[i] -= nx * pen * wi; y[i] -= ny * pen * wi; x[j] += nx * pen * wj; y[j] += ny * pen * wj;
  if (type[i] && type[j] && I.fric && !((I.gnd[i] | I.gnd[j]) & LOOSE)) {
    f32 wetF = (wet[i] || wet[j]) ? F.wetFriction : 1, muS = F.muS * wetF, muK = F.muK * wetF;
    f32 rx = (x[i] - I.px[i]) - (x[j] - I.px[j]), ry = (y[i] - I.py[i]) - (y[j] - I.py[j]);
    f32 dt = ry * nx - rx * ny, adt = __builtin_fabsf(dt);
    f32 corr = adt <= muS * pen ? dt : dt * fmin_(1, muK * pen / adt);
    x[i] += ny * corr * wi; y[i] -= nx * corr * wi; x[j] -= ny * corr * wj; y[j] += nx * corr * wj;
  }
}
INL void viscSand(i32 i, i32 j) {    // inelastische Kornstöße
  f32 dx = I.x[j] - I.x[i], dy = I.y[j] - I.y[i], d2 = dx * dx + dy * dy, R = (I.r[i] + I.r[j]) * 1.08f;
  if (d2 >= R * R) return;
  f32 w = F.sandDamp * (1 - __builtin_sqrtf(d2) / R) * 0.5f, a = (I.vx[j] - I.vx[i]) * w, b = (I.vy[j] - I.vy[i]) * w;
  I.vx[i] += a; I.vy[i] += b; I.vx[j] -= a; I.vy[j] -= b;
}
INL void viscMixed(i32 s, i32 o) {   // s = Korn, o = Tropfen: Eintauchgrad, Darcy-Größen, Haftbedingung
  f32 dx = I.x[o] - I.x[s], dy = I.y[o] - I.y[s], d2 = dx * dx + dy * dy; if (d2 >= F.HK * F.HK) return;
  f32 d = __builtin_sqrtf(d2), q = 1 - d / F.HK, w = q * q, *vx = I.vx, *vy = I.vy;
  I.nw[s] += w; I.swx[s] += w * vx[o]; I.swy[s] += w * vy[o];
  I.nw[o] += w; I.swx[o] += w * vx[s]; I.swy[o] += w * vy[s];
  I.rho[o] += w * F.sandRho; I.rhoN[o] += w * q * F.sandRho;
  f32 R = (I.r[s] + I.r[o]) * 1.5f;
  if (d < R) { f32 k = F.sandWaterVisc * (1 - d / R); vx[o] += (vx[s] - vx[o]) * k; vy[o] += (vy[s] - vy[o]) * k; }
}

// ---------- Paarschleifen ----------
// Wasser–Wasser: Partikel sind nach Zellen sortiert, Nachbarzellen einer Zeile liegen direkt hintereinander.
// Partikel i läuft gegen zwei zusammenhängende Bereiche, 4 Partner pro Befehl.
// Alles mit Sand: Nachbarliste (SLOTS Plätze je Partikel), einmal je Gitteraufbau gefüllt.
enum { PRE, MAIN, FIRST, VISC };
#define LD(p) wasm_v128_load(p)
#define SP(v) wasm_f32x4_splat(v)
#define ADD wasm_f32x4_add
#define SUB wasm_f32x4_sub
#define MUL wasm_f32x4_mul
#define AND wasm_v128_and
#define SLOTS 24
#define CX 2                       // Zellen sind 1/CX so breit wie hoch
static const i32 TAIL[8] = { -1, -1, -1, -1, 0, 0, 0, 0 };
INL f32 hsum(V v) { v = ADD(v, wasm_i32x4_shuffle(v, v, 2, 3, 0, 1)); return wasm_f32x4_extract_lane(v, 0) + wasm_f32x4_extract_lane(v, 1); }
INL V isWater(const u8 *t) {
  return wasm_i32x4_eq(wasm_u32x4_extend_low_u16x8(wasm_u16x8_extend_low_u8x16(wasm_v128_load32_zero(t))), wasm_i32x4_splat(0));
}
// Am Laufende nur gültige Spuren schreiben: dahinter liegen Partikel eines anderen Threads
INL void st(f32 *p, V v, i32 k) {
  if (k >= 4) { wasm_v128_store(p, v); return; }
  wasm_v128_store32_lane(p, v, 0); if (k > 1) wasm_v128_store32_lane(p + 1, v, 1); if (k > 2) wasm_v128_store32_lane(p + 2, v, 2);
}

typedef struct { V HH, one, IHK, half, eps, zero, kP, kN, dmax, rho0, visc, IR; } K;
INL K consts(void) {
  const f32 hh = F.h * F.h;
  return (K){ SP(F.HK * F.HK), SP(1), SP(1 / F.HK), SP(0.5f), SP(1e-12f), SP(0), SP(hh * F.kP * 0.5f), SP(hh * F.kN * 0.5f), SP(F.dmax),
              SP(2 * F.rho0), SP(F.viscosity * 0.5f), SP(1 / (3 * F.rWater)) };
}
INL void water(const K c, i32 i, const i32 *lim, const int mode, const int mixed) {
  f32 *x = I.x, *y = I.y, *vx = I.vx, *vy = I.vy, *rho = I.rho, *rhoN = I.rhoN;
  const V xi = SP(x[i]), yi = SP(y[i]), rhi = SUB(SP(rho[i]), c.rho0), rni = SP(rhoN[i]), vxi = SP(vx[i]), vyi = SP(vy[i]);
  V a0 = c.zero, a1 = c.zero, a2 = c.zero, a3 = c.zero;
  for (int part = 0; part < 2; part++)
  for (i32 b = lim[2 * part], e = lim[2 * part + 1]; b < e; b += 4) {
    const i32 k = e - b;
    V X = LD(x + b), Y = LD(y + b), dx = SUB(X, xi), dy = SUB(Y, yi), d2 = ADD(MUL(dx, dx), MUL(dy, dy));
    V m = AND(wasm_f32x4_lt(d2, c.HH), wasm_f32x4_gt(d2, c.eps));
    if (k < 4) m = AND(m, LD(TAIL + 4 - k));
    if (mixed) m = AND(m, isWater(I.type + b));
    if (!wasm_v128_any_true(m)) continue;
    if (mode == FIRST) {
      V R = ADD(SP(I.r[i]), LD(I.r + b));
      u32 s = wasm_i32x4_bitmask(AND(m, wasm_f32x4_lt(d2, MUL(MUL(R, R), SP(1.8f)))));
      if (s) I.wet[i] = 1;
      for (; s; s &= s - 1) { i32 j = b + __builtin_ctz(s); if (I.nc[i] < 255) I.nc[i]++; if (I.nc[j] < 255) I.nc[j]++; I.wet[j] = 1; }
    }
    V d = wasm_f32x4_sqrt(d2), q = SUB(c.one, MUL(d, c.IHK)), rj = LD(rho + b), nj = LD(rhoN + b);
    if (mode == VISC) {   // Dichte für den nächsten Teilschritt + Viskosität (XSPH, Reichweite 3 Tropfenradien)
      V q2 = AND(MUL(q, q), m), q3 = MUL(q2, q);
      a0 = ADD(a0, q2); a1 = ADD(a1, q3); st(rho + b, ADD(rj, q2), k); st(rhoN + b, ADD(nj, q3), k);
      V w = AND(m, MUL(c.visc, wasm_f32x4_pmax(c.zero, SUB(c.one, MUL(d, c.IR))))), VX = LD(vx + b), VY = LD(vy + b);
      V ux = MUL(SUB(VX, vxi), w), uy = MUL(SUB(VY, vyi), w);
      a2 = ADD(a2, ux); a3 = ADD(a3, uy); st(vx + b, SUB(VX, ux), k); st(vy + b, SUB(VY, uy), k);
    } else {              // Druck: Double Density Relaxation (Clavet et al. 2005), nur abstoßend
      V P = MUL(c.kP, wasm_f32x4_pmax(c.zero, ADD(rhi, rj))), PN = MUL(MUL(c.kN, ADD(rni, nj)), q);
      V D = AND(m, wasm_f32x4_div(MUL(wasm_f32x4_pmin(MUL(q, ADD(P, PN)), c.dmax), c.half), d));
      V ux = MUL(dx, D), uy = MUL(dy, D);
      a0 = ADD(a0, ux); a1 = ADD(a1, uy); st(x + b, ADD(X, ux), k); st(y + b, ADD(Y, uy), k);
    }
  }
  if (mode == VISC) { rho[i] += hsum(a0); rhoN[i] += hsum(a1); vx[i] += hsum(a2); vy[i] += hsum(a3); }
  else { x[i] -= hsum(a0); y[i] -= hsum(a1); }
}
INL void sandPairs(i32 i, const int mode) {
  const u8 *type = I.type; const i32 *l = I.list + i * SLOTS, n = I.nList[i];
  for (i32 k = 0; k < n; k++) {
    const i32 j = l[k], mix = type[i] != type[j];
    if (mode == VISC) { if (!mix) viscSand(i, j); else if (type[i]) viscMixed(i, j); else viscMixed(j, i); }
    else { contact(i, j, mode == FIRST); if (mix && mode != PRE) { if (type[i]) sandPress(j, i); else sandPress(i, j); } }
  }
}
// Suchbereiche von Partikel i: Rest der eigenen Zelle + rechts davon, darunter die volle Breite
INL void limits(i32 i, i32 rr, i32 *lim) {
  const i32 cols = I.gCols, *cs = I.cellStart, c = I.pCell[i], lo = rr * cols, hi = lo + cols - 1;
  const i32 cl = c - CX < lo ? lo : c - CX, ch = c + CX > hi ? hi : c + CX;
  lim[0] = i + 1; lim[1] = cs[ch + 1]; lim[2] = lim[3] = 0;
  if (rr + 1 < I.gRows) { lim[2] = cs[cl + cols]; lim[3] = cs[ch + cols + 1]; }
}
INL void pairsBand(i32 band, const int mode, const int mixed) {
  const K c = consts(); i32 lim[4];
  for (i32 rr = bandRow[band] - 1; rr >= bandRow[band + 1]; rr--)       // von unten nach oben
    for (i32 i = I.cellStart[rr * I.gCols], end = I.cellStart[(rr + 1) * I.gCols]; i < end; i++) {
      if (mode != PRE && !(mixed && I.type[i])) { limits(i, rr, lim); water(c, i, lim, mode, mixed); }
      if (mixed) sandPairs(i, mode);
    }
}
// Nachbarliste aller Paare mit Sand. Reserve wie beim Gitter: gilt für zwei Teilschritte.
static void buildList(i32 band) {
  const f32 Rs = 2 * F.rSand * 1.342f + 0.02f * F.cell, Rw = F.cell; const V RS = SP(Rs * Rs), RW = SP(Rw * Rw); i32 lim[4];
  for (i32 rr = bandRow[band] - 1; rr >= bandRow[band + 1]; rr--)
    for (i32 i = I.cellStart[rr * I.gCols], end = I.cellStart[(rr + 1) * I.gCols]; i < end; i++) {
      i32 n = 0, *l = I.list + i * SLOTS; const i32 t = I.type[i]; const V xi = SP(I.x[i]), yi = SP(I.y[i]);
      limits(i, rr, lim);
      for (int part = 0; part < 2; part++) for (i32 b = lim[2 * part], e = lim[2 * part + 1]; b < e; b += 4) {
        V dx = SUB(LD(I.x + b), xi), dy = SUB(LD(I.y + b), yi), d2 = ADD(MUL(dx, dx), MUL(dy, dy)), w = isWater(I.type + b);
        V m = t ? wasm_f32x4_lt(d2, wasm_v128_bitselect(RW, RS, w)) : wasm_v128_andnot(wasm_f32x4_lt(d2, RW), w);
        u32 s = wasm_i32x4_bitmask(m); if (e - b < 4) s &= (1u << (e - b)) - 1;
        for (; s && n < SLOTS; s &= s - 1) l[n++] = b + __builtin_ctz(s);
      }
      I.nList[i] = n;
    }
}
static void pairs(i32 band, i32 mode) {
  if (I.nSand) switch (mode) {
    case PRE: pairsBand(band, PRE, 1); break; case MAIN: pairsBand(band, MAIN, 1); break;
    case FIRST: pairsBand(band, FIRST, 1); break; default: pairsBand(band, VISC, 1);
  } else switch (mode) {
    case MAIN: pairsBand(band, MAIN, 0); break; case FIRST: pairsBand(band, FIRST, 0); break; case VISC: pairsBand(band, VISC, 0);
  }
}

// ---------- Schleifen über einzelne Partikel ----------
static void integrate(i32 a, i32 e) {
  const f32 h = F.h, v2max = F.vmax * F.vmax;
  f32 *x = I.x, *y = I.y, *vx = I.vx, *vy = I.vy;
  for (i32 i = a; i < e; i++) {
    if (I.rest[i] >= REST) {
      const f32 q = I.nw[i], a = q > 0 ? I.swx[i] / q : 0, b = q > 0 ? I.swy[i] / q : 0;
      if (I.nc[i] >= 2 && !(F.Wpx != 0 && I.nc[i] < 6) && a * a + b * b < WAKE * WAKE) { vx[i] = vy[i] = 0; I.px[i] = x[i]; I.py[i] = y[i]; continue; }
      I.rest[i] = 0;
    }
    const i32 t = I.type[i], nc = I.nc[i]; const f32 drag = t ? F.drag1 : F.drag0;
    f32 ax = 0, ay = F.G, u = vx[i], v = vy[i], wf = 0;
    if (F.Wpx != 0) {   // Windschatten
      i32 c = (i32)__builtin_floorf(x[i] / F.wc), rr = (i32)__builtin_floorf(y[i] / F.wc);
      wf = c < 0 || c >= I.wCols || rr < 0 || rr >= I.wRows ? 1 : I.shelter[rr * I.wCols + c];
    }
    // Luftwiderstand/Wind wirkt nur auf exponierte Partikel (wenige Nachbarn)
    const f32 rel = F.Wpx * wf - u;
    if (nc <= 1) { ax = drag * rel; ay -= drag * v; }
    else if (nc < 6 && rel * F.Wpx > 0) ax = drag * (nc <= 3 ? 1.f : (6 - nc) / 3.f) * rel;   // Wind schiebt nur, bremst nicht
    u += ax * h; v += ay * h;
    const f32 nw = I.nw[i];
    if (nw > 0) {
      const f32 f = fmin_(1, nw / F.sandSubFull), k = fmin_(1, (t ? F.sandWaterDrag : F.darcy) * f * h);
      if (t) v -= F.G * f / F.grainDens * h;      // Sand im Wasser: Auftrieb; sonst Porenwasser: Darcy-Reibung
      u += (I.swx[i] / nw - u) * k; v += (I.swy[i] / nw - v) * k;
    }
    const f32 v2 = u * u + v * v;
    if (v2 > v2max) { const f32 f = F.vmax / __builtin_sqrtf(v2); u *= f; v *= f; }
    vx[i] = u; vy[i] = v; I.px[i] = x[i]; I.py[i] = y[i]; x[i] += u * h; y[i] += v * h;
  }
}
INL i32 cross(f32 ax, f32 ay, f32 bx, f32 by, f32 cx, f32 cy, f32 dx, f32 dy) {
  f32 d1x = bx - ax, d1y = by - ay, d2x = dx - cx, d2y = dy - cy, den = d1x * d2y - d1y * d2x;
  if (__builtin_fabsf(den) < 1e-9f) return 0;
  f32 t = ((cx - ax) * d2y - (cy - ay) * d2x) / den, u = ((cx - ax) * d1y - (cy - ay) * d1x) / den;
  return t >= 0 && t <= 1 && u >= 0 && u <= 1;
}
// Partikel gegen Striche (Kapseln) inkl. Anti-Tunneling
static void collide(i32 a, i32 e) {
  f32 *x = I.x, *y = I.y, *px = I.px, *py = I.py; const f32 is = 1 / F.scell;
  for (i32 i = a; i < e; i++) {
    if (I.rest[i] >= REST) continue;
    i32 c = clampi((i32)((y[i] + F.margin) * is), I.sgRows - 1) * I.sgCols + clampi((i32)((x[i] + F.margin) * is), I.sgCols - 1);
    const i32 k0 = I.sgStart[c], k1 = I.sgStart[c + 1]; if (k0 == k1) continue;
    const f32 mu = (I.type[i] ? F.wallMu1 : F.wallMu0) * (I.wet[i] ? F.wetFriction : 1);
    for (i32 k = k0; k < k1; k++) {
      const i32 s = I.sgIdx[k]; const f32 ax = I.segAx[s], ay = I.segAy[s], abx = I.segBx[s] - ax, aby = I.segBy[s] - ay, l2 = abx * abx + aby * aby;
      f32 t = l2 > 0 ? ((x[i] - ax) * abx + (y[i] - ay) * aby) / l2 : 0; t = t < 0 ? 0 : t > 1 ? 1 : t;
      const f32 dx = x[i] - ax - t * abx, dy = y[i] - ay - t * aby, R = I.segR[s] + I.r[i], d2 = dx * dx + dy * dy;
      if (d2 < (R + 2 * I.r[i]) * (R + 2 * I.r[i])) {   // Wand in der Nähe stützt seitlich, flacher Boden trägt
        if (dx * dx > 0.1f * d2) I.gnd[i] |= dx > 0 ? LEFT : RIGHT;
        if (d2 < R * R && dy < 0 && dy * dy > 0.67f * d2) I.gnd[i] |= FLOOR;
      }
      if (d2 >= R * R) continue;
      const f32 d = __builtin_sqrtf(d2); f32 nx, ny;
      if (d < 1e-6f) { const f32 l = l2 > 0 ? __builtin_sqrtf(l2) : 1; nx = -aby / l; ny = abx / l; } else { nx = dx / d; ny = dy / d; }
      const f32 pen = R - d; x[i] += nx * pen; y[i] += ny * pen;
      if (mu > 0) {
        const f32 dt = (y[i] - py[i]) * nx - (x[i] - px[i]) * ny, adt = __builtin_fabsf(dt), corr = adt <= mu * pen ? dt : dt * mu * pen / adt;
        x[i] += ny * corr; y[i] -= nx * corr;
      }
    }
    // Bahn px->x darf keine Strich-Mittellinie kreuzen
    for (i32 k = k0; k < k1; k++) {
      const i32 s = I.sgIdx[k];
      if (cross(px[i], py[i], x[i], y[i], I.segAx[s], I.segAy[s], I.segBx[s], I.segBy[s])) { x[i] = px[i]; y[i] = py[i]; break; }
    }
  }
}
static void velocity(i32 a, i32 e) {   // Geschwindigkeit aus Positionen; Summen für den Dichtedurchlauf nullen
  const V ih = SP(1 / F.h); const i32 n = e - a;
  // Sandkontakte sind plastisch: Das Auflösen einer Überlappung darf ein Korn je Teilschritt nur um dv = 4g·h
  // beschleunigen. Sonst spritzen Körner aus dichten Haufen, sobald die Bearbeitungsreihenfolge ungünstig ist.
  // Die Lage bleibt korrigiert, nur px wird nachgezogen, sodass daraus weniger Geschwindigkeit entsteht.
  if (I.nSand) for (i32 i = a; i < e; i++) {
    if (!I.type[i]) continue;
    const f32 lim = __builtin_sqrtf(I.vx[i] * I.vx[i] + I.vy[i] * I.vy[i]) + 4 * F.G * F.h;
    const f32 dx = I.x[i] - I.px[i], dy = I.y[i] - I.py[i], l = __builtin_sqrtf(dx * dx + dy * dy);
    if (l > lim * F.h) { const f32 k = lim * F.h / l; I.px[i] = I.x[i] - dx * k; I.py[i] = I.y[i] - dy * k; }
  }
  for (i32 i = a; i < e; i += 4) {     // Bereiche beginnen bei Vielfachen von 4, das Feldende ist aufgefüllt
    wasm_v128_store(I.vx + i, MUL(SUB(LD(I.x + i), LD(I.px + i)), ih)); wasm_v128_store(I.vy + i, MUL(SUB(LD(I.y + i), LD(I.py + i)), ih));
  }
  __builtin_memset(I.rho + a, 0, n * 4); __builtin_memset(I.rhoN + a, 0, n * 4);
  __builtin_memset(I.nw + a, 0, n * 4); __builtin_memset(I.swx + a, 0, n * 4); __builtin_memset(I.swy + a, 0, n * 4);
}
static void settle(i32 a, i32 e) {     // einmal je Bild
  for (i32 i = a; i < e; i++) {
    if (!I.type[i]) continue;
    if (I.rest[i] >= REST) { if (!CARRIED(I.gnd[i])) I.rest[i] = 0; else continue; }
    if (STEEP(I.gnd[i]) && I.nc[i] >= 2) I.gnd[i] |= LOOSE; else I.gnd[i] &= ~LOOSE;
    const f32 dx = I.x[i] - I.ax[i], dy = I.y[i] - I.ay[i];
    if (I.nc[i] >= 2 && dx * dx + dy * dy < F.creep * F.creep) { if (I.rest[i] < REST - 1 || CARRIED(I.gnd[i])) I.rest[i]++; }
    else { I.ax[i] = I.x[i]; I.ay[i] = I.y[i]; I.rest[i] = 0; }
  }
}
static void cells(i32 a, i32 e) {
  const f32 ic = 1 / F.cell, icx = CX * ic;
  for (i32 i = a; i < e; i++)
    I.pCell[i] = clampi((i32)((I.y[i] + F.margin) * ic), I.gRows - 1) * I.gCols + clampi((i32)((I.x[i] + F.margin) * icx), I.gCols - 1);
}
static void permute(i32 f) {           // Feld f in Zellreihenfolge umsortieren
  const i32 n = I.n, *o = I.order;
  if (f == 2 || f == 3 || (f >= 11 && f <= 15 && !I.nSand)) return;   // px/py werden neu gesetzt, nw/swx/swy sind ohne Sand 0
  if (f < 16) { f32 *s = (&I.x)[f], *t = I.tmp + f * (I.maxP + 4); for (i32 k = 0; k < n; k++) t[k] = s[o[k]]; __builtin_memcpy(s, t, n * 4); }
  else { u8 *s = (&I.type)[f - 16], *t = (u8 *)(I.tmp + f * (I.maxP + 4)); for (i32 k = 0; k < n; k++) t[k] = s[o[k]]; __builtin_memcpy(s, t, n); }
}

// ---------- Phasen und Threads ----------
enum { P_PAIR0, P_PAIR1, P_INT, P_COLL, P_VEL, P_CELL, P_PERM, P_SAVE, P_COLLVEL, P_LIST, P_SETTLE };
#define CHUNK 1024
static i32 phase, arg;
static void job(i32 c) {
  const i32 a = c * CHUNK, e = a + CHUNK < I.n ? a + CHUNK : I.n;
  switch (phase) {
    case P_PAIR0: pairs(2 * c, arg); break; case P_PAIR1: pairs(2 * c + 1, arg); break;
    case P_INT: integrate(a, e); break; case P_COLL: collide(a, e); break;
    case P_COLLVEL: collide(a, e); velocity(a, e); break;
    case P_SETTLE: settle(a, e); break;
    case P_LIST: buildList(c); break;
    case P_CELL: cells(a, e); break; case P_PERM: permute(c); break;
    case P_SAVE: __builtin_memcpy(I.px + a, I.x + a, (e - a) * 4); __builtin_memcpy(I.py + a, I.y + a, (e - a) * 4); break;
  }
}
#ifdef MT
// ticket = Paketzahl << 16 | nächstes Paket: beschreibt sich selbst, ein verspäteter Worker kann nichts verwechseln.
// Paketdaten ändern sich nur, wenn alle ausgegebenen Pakete fertig sind (done).
static u32 ticket; static i32 done, gen, sleepers;
#define LOAD(p) __atomic_load_n(p, __ATOMIC_SEQ_CST)
INL i32 take(void) {
  u32 t = LOAD(&ticket); if ((t & 0xffff) >= t >> 16) return 0;
  t = __atomic_fetch_add(&ticket, 1, __ATOMIC_SEQ_CST); if ((t & 0xffff) >= t >> 16) return 0;
  job(t & 0xffff); __atomic_fetch_add(&done, 1, __ATOMIC_SEQ_CST); return 1;
}
EXP(wake) void wake(void) { __atomic_fetch_add(&gen, 1, __ATOMIC_SEQ_CST); if (LOAD(&sleepers)) __builtin_wasm_memory_atomic_notify(&gen, 64); }
EXP(worker) void worker(void) {
  for (i32 idle = 0;;) {
    if (take()) { idle = 0; continue; }
    if (++idle < 60000) continue;      // kurz aktiv warten (Phasen folgen im µs-Abstand), dann bis zum nächsten Bild schlafen
    i32 g = LOAD(&gen); __atomic_fetch_add(&sleepers, 1, __ATOMIC_SEQ_CST);
    __builtin_wasm_memory_atomic_wait32(&gen, g, -1);
    __atomic_fetch_sub(&sleepers, 1, __ATOMIC_SEQ_CST); idle = 0;
  }
}
static void run(i32 p, i32 a, i32 n) {
  if (n <= 0) return;
  if (n > 1 && LOAD(&sleepers)) wake();
  phase = p; arg = a;
  __atomic_store_n(&done, 0, __ATOMIC_SEQ_CST); __atomic_store_n(&ticket, (u32)n << 16, __ATOMIC_SEQ_CST);
  while (take());
  while (LOAD(&done) < n);
}
#else
EXP(wake) void wake(void) {}
static void run(i32 p, i32 a, i32 n) { phase = p; arg = a; for (i32 c = 0; c < n; c++) job(c); }
#endif
#define CHUNKS ((I.n + CHUNK - 1) / CHUNK)

// Gitter aufbauen; sort = Partikel dabei in Zellreihenfolge bringen (danach ist Index = Gitterplatz)
EXP(grid) void grid(void) {
  const i32 n = I.n, nc = I.gCols * I.gRows; i32 *cs = I.cellStart, *pc = I.pCell, *o = I.order;
  run(P_CELL, 0, CHUNKS);
  __builtin_memset(cs, 0, (nc + 2) * 4);
  for (i32 i = 0; i < n; i++) cs[pc[i] + 2]++;
  for (i32 c = 2, acc = 0; c <= nc + 1; c++) { acc += cs[c]; cs[c] = acc; }
  for (i32 i = 0; i < n; i++) o[cs[pc[i] + 1]++] = i;      // danach ist cs[c] der Anfang von Zelle c
  if (I.nSand) for (i32 c = 0; c < nc; c++)                // Sand: innerhalb der Zelle von unten nach oben (Schock-Propagation)
    for (i32 k = cs[c] + 1; k < cs[c + 1]; k++) {
      const i32 q = o[k]; const f32 Y = I.y[q]; i32 m = k;
      while (m > cs[c] && I.y[o[m - 1]] < Y) { o[m] = o[m - 1]; m--; }
      o[m] = q;
    }
  run(P_PERM, 0, 21);
  for (i32 i = 0; i < n; i++) o[i] = pc[o[i]];
  __builtin_memcpy(pc, o, n * 4);
  // Bänder mit etwa gleich vielen Partikeln, Band 0 unten, jedes mindestens eine Zeile hoch
  const i32 want = I.threads > 1 ? I.threads * 8 : 1, per = n / want + 1;
  i32 b = 0, top = I.gRows; bandRow[0] = top;
  for (i32 rr = I.gRows - 1; rr >= 0; rr--)
    if (cs[top * I.gCols] - cs[rr * I.gCols] >= per && b < MAXBANDS - 1) { bandRow[++b] = rr; top = rr; }
  if (top > 0) bandRow[++b] = 0;
  nBands = b;
  if (I.nSand) run(P_LIST, 0, nBands);   // schreibt nur eigene Plätze, keine Zweiteilung nötig
}
EXP(pairPhase) void pairPhase(i32 mode) { run(P_PAIR0, mode, (nBands + 1) / 2); run(P_PAIR1, mode, nBands / 2); }
EXP(preStab) void preStab(void) { I.fric = 0; run(P_SAVE, 0, CHUNKS); pairPhase(PRE); run(P_COLL, 0, CHUNKS); I.fric = 1; }
EXP(integrateAll) void integrateAll(void) { run(P_INT, 0, CHUNKS); }
EXP(collideVel) void collideVel(void) { run(P_COLLVEL, 0, CHUNKS); }
EXP(resetContacts) void resetContacts(void) { __builtin_memset(I.nc, 0, I.n); __builtin_memset(I.wet, 0, I.n);
  // Bodenkontakt eingerasteter Körner bleibt gültig (sie prüfen keine Striche; ändern sich Striche, weckt JS alle)
  for (i32 i = 0; i < I.n; i++) I.gnd[i] &= I.rest[i] >= REST ? FLOOR : LOOSE;
}
EXP(settleAll) void settleAll(void) { if (I.nSand) run(P_SETTLE, 0, CHUNKS); }
