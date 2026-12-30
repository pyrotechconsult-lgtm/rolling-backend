"""Roll-stack deflection by two coupled Euler beams (work and backup roll) on a contact spring, plus roll design checks."""
from __future__ import annotations
import math
import numpy as np

E, NU = 210e9, 0.3
def _beam(n, L, EI):
    le = L / (n - 1); k = EI / le ** 3 * np.array([[12, 6 * le, -12, 6 * le], [6 * le, 4 * le ** 2, -6 * le, 2 * le ** 2], [-12, -6 * le, 12, -6 * le], [6 * le, 2 * le ** 2, -6 * le, 4 * le ** 2]])
    K = np.zeros((2 * n, 2 * n))
    for i in range(n - 1): K[2 * i:2 * i + 4, 2 * i:2 * i + 4] += k
    return K

def stack(F_MN, width, wr_d, bur_d, barrel, bend_kN=0.0, wr_crown=0.0, bur_crown=0.0, thermal_crown=0.0, wear=0.0, h_exit=2.6, h_in=3.25, c_in=0.03, n=61, high=4):
    """All mm except force MN, bending kN per chock, crowns mm on diameter. Returns the loaded exit profile estimate (uncalibrated)."""
    Lb = barrel * 1e-3; x = np.linspace(-Lb / 2, Lb / 2, n); dx = x[1] - x[0]; w = np.ones(n) * dx; w[[0, -1]] /= 2
    b = width * 1e-3; load = np.where(abs(x) <= b / 2 + 1e-9, 1.0, 0.0) * w; load *= F_MN * 1e6 / load.sum()
    Iw = math.pi * (wr_d * 1e-3) ** 4 / 64; Ib = math.pi * (bur_d * 1e-3) ** 4 / 64
    s = 2 * x / Lb; gapc = (wr_crown + thermal_crown - wear) * 1e-3 / 2 * (1 - s ** 2) + bur_crown * 1e-3 / 2 * (1 - s ** 2)
    if high >= 4:
        kf = 1.0e10 * 1.6       # N/m2 per unit length contact stiffness (order E/ln term)
        nn = 4 * n; K = np.zeros((nn, nn)); f = np.zeros(nn); K[:2 * n, :2 * n] = _beam(n, Lb, E * Iw); K[2 * n:, 2 * n:] = _beam(n, Lb, E * Ib)
        wi, bi = 2 * np.arange(n), 2 * n + 2 * np.arange(n); active = np.ones(n, bool); arm = 0.35
        for _ in range(25):
            A = K.copy(); g = f.copy(); c = kf * w * active
            A[wi, wi] += c; A[bi, bi] += c; A[wi, bi] -= c; A[bi, wi] -= c; g[wi] += load - c * gapc; g[bi] += c * gapc
            Bd = bend_kN * 1e3; g[1] -= Bd * arm; g[2 * n - 1] += Bd * arm            # bending moment at the barrel ends
            ks = 5e10; A[bi[0], bi[0]] += ks; A[bi[-1], bi[-1]] += ks                                             # chock seats
            u = np.linalg.solve(A, g); q = kf * (u[wi] - u[bi] + gapc); na = q > 0
            if (na == active).all(): break
            active = na if na.any() else active
        yw = u[wi]; contact = np.maximum(q, 0) / 1e6
    else:
        K = _beam(n, Lb, E * Iw); f = np.zeros(2 * n); f[::2] = load; K[0, 0] += 5e10; K[-2, -2] += 5e10; f[1] -= bend_kN * 1e3 * .35; f[-1] += bend_kN * 1e3 * .35; yw = np.linalg.solve(K, f)[::2]; contact = np.zeros(n)
    camber = (wr_crown + thermal_crown - wear) * 1e-3 / 2 * (1 - s ** 2); surf = yw - camber       # roll surface lift
    m = abs(x) <= b / 2 + 1e-9; prof = 2 * (surf - surf[n // 2]) * 1e3; h = h_exit + prof          # mm
    edge = b / 2 - 0.040; cr = -2 * float(np.interp(edge, x, surf) - surf[n // 2]) * 1e3; ratio = cr / h_exit - c_in / h_in
    di = ratio * 1e5 * 0.35             # part of the mismatch relieved by lateral flow; labelled assumption
    lim_c, lim_e = 40 * (h_exit / width) ** 1.86 * 1e5, 80 * (h_exit / width) ** 1.86 * 1e5
    return dict(y=(x[m] * 1e3).tolist(), h=h[m].tolist(), crown_C40_mm=cr, flatness_IU=di, shape="edge wave" if di > lim_c else "centre buckle" if di < -lim_e else "flat within screening limit", contact_N_per_um=contact.tolist(), y_barrel=(x * 1e3).tolist(),
                deflection_mm=float((yw.max() - yw.min()) * 1e3), limits_IU=[-lim_e, lim_c], quality="unavailable: no calibrated roll-stack data or shape measurement")

def design_checks(F_MN, M_kNm, width, wr_d, bur_d, barrel, neck_d, rpm, hours=8, high=4, p_peak=0.0):
    F, d = F_MN * 1e6, wr_d * 1e-3; a = (barrel + 0.8 * wr_d) * 1e-3; dn = neck_d * 1e-3
    Dq = bur_d if high >= 4 else wr_d; Mb = F / 4 * (a - width * 1e-3 / 2); sb = 32 * Mb / (math.pi * (Dq * 1e-3) ** 3) / 1e6
    tn = 16 * M_kNm * 1e3 / (math.pi * dn ** 3) / 1e6; q = F / (barrel * 1e-3); Req = 1 / (2 / d + 2 / (bur_d * 1e-3)); Es = E / (2 * (1 - NU ** 2)); half = math.sqrt(4 * q * Req / (math.pi * Es))
    hertz = 2 * q / (math.pi * half) / 1e6 if high >= 4 else 0.0; km = rpm * 60 * hours * math.pi * d / 1000
    wear = 3.0e-7 * km * F_MN * 1e3 / (width * 1e-3)       # Archard-type, mm on diameter, placeholder coefficient
    return dict(bending_MPa=sb, neck_torsion_MPa=tn, hertz_MPa=hertz, rolled_km=km, wear_mm=wear, sf_bending=450 / sb if sb else None, sf_neck=180 / tn if tn else None, sf_hertz=2400 / hertz if hertz else None, allowables=dict(bending=450, torsion=180, hertz=2400, note="placeholder forged-steel allowables; enter supplier values"))
def thermal_crown(T_center, T_edge, d_mm, alpha=11.5e-6): return alpha * (1 + NU) * (T_center - T_edge) * d_mm
