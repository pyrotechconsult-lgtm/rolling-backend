"""Through-thickness implicit finite-volume strip/slab model with asymmetric faces and a closed heat ledger."""
from __future__ import annotations
import numpy as np
from scipy.linalg import solve_banded
from .units import SIGMA_SB, KELVIN

# Illustrative low-carbon steel properties; replace with a site property pack.
_T = [0, 200, 400, 600, 800, 1000, 1200, 1500]
_K = [52, 49, 42, 35.5, 27, 27.5, 30, 33]
_C = [460, 525, 605, 740, 690, 650, 680, 700]
_Hh = np.concatenate([[0], np.cumsum(np.diff(_T) * (np.array(_C[1:]) + np.array(_C[:-1])) / 2)])
def k_steel(T): return np.interp(T, _T, _K)
def cp_steel(T): return np.interp(T, _T, _C)
def enthalpy(T):
    """J/kg relative to 0 degC, exact integral of the piecewise-linear cp."""
    T = np.asarray(T, float); i = np.clip(np.searchsorted(_T, T, "right") - 1, 0, len(_T) - 2); t0 = np.array(_T)[i]; c0 = np.array(_C)[i]
    s = (np.array(_C)[i + 1] - c0) / (np.array(_T)[i + 1] - t0); d = T - t0; return _Hh[i] + c0 * d + s * d * d / 2
def T_of_h(H):
    H = np.asarray(H, float); T = np.interp(H, _Hh, _T)
    for _ in range(4): T = T - (enthalpy(T) - H) / cp_steel(T)
    return T

class Slab:
    """N cells across the thickness. Fluxes are positive when heat leaves the strip. J/m2 of one side of strip area."""
    def __init__(self, h_mm, T, n=15, rho=7850.0):
        self.h, self.n, self.rho = h_mm * 1e-3, n, rho; self.T = np.full(n, float(T)) if np.isscalar(T) else np.array(T, float); self.max_resid = 0.0
    @property
    def mean(self): return float(T_of_h(enthalpy(self.T).mean()))
    @property
    def Hm(self): return float(enthalpy(self.T).mean())      # J/kg
    def surf(self): return float(self.T[0]), float(self.T[-1])
    def thin(self, h_mm): self.h = h_mm * 1e-3                # plane-strain reduction keeps the normalized profile

    def step(self, dt, top, bot, q_vol=0.0):
        """top/bot: lists of (kind, coefficient, T_sink) with kind 'h' (W/m2K) or 'rad' (emissivity). q_vol in W/m3.
        Returns J/m2 removed by each listed mechanism, plus the enthalpy residual."""
        n, dx, rho = self.n, self.h / self.n, self.rho; T0 = self.T; H0 = enthalpy(T0); T = T0.copy()
        q = np.broadcast_to(np.asarray(q_vol, float), (n,))
        for _ in range(6):
            k = k_steel((T[1:] + T[:-1]) / 2) / dx; kb = k_steel(T)
            dHdT = cp_steel(T); C = rho * dx / dt
            def face(b, Ts):      # half-cell resistance in series, radiation linearized at the current surface estimate
                g = [(c if kd == "h" else c * SIGMA_SB * ((Ts + KELVIN) ** 2 + (Ts_ + KELVIN) ** 2) * (Ts + Ts_ + 2 * KELVIN)) for kd, c, Ts_ in b]
                G = sum(g); 
                return g, G
            out = []
            for idx, b in ((0, top), (-1, bot)):
                Ts = T[idx]
                for _ in range(4):
                    g, G = face(b, Ts); R = 2 * kb[idx] / dx; Ts = (R * T[idx] + sum(a * s[2] for a, s in zip(g, b))) / (R + G) if G else T[idx]
                U = R * G / (R + G) if G else 0.0; Tm = sum(a * s[2] for a, s in zip(g, b)) / G if G else 0.0; out.append((g, G, U, Tm, R, b))
            D = C * dHdT; D = D.copy(); D[:-1] += k; D[1:] += k; D[0] += out[0][2]; D[-1] += out[1][2]
            rhs = C * (dHdT * T - (enthalpy(T) - H0)) + q * dx; rhs[0] += out[0][2] * out[0][3]; rhs[-1] += out[1][2] * out[1][3]
            A = np.zeros((3, n)); A[1] = D; A[0, 1:] = -k; A[2, :-1] = -k
            Tn = solve_banded((1, 1), A, rhs); e = float(abs(Tn - T).max()); T = Tn
            if e < 1e-6: break
        flux = []
        for idx, (g, G, U, Tm, R, b) in zip((0, -1), out):
            Ts = (R * T[idx] + G * Tm) / (R + G) if G else T[idx]; flux.append([a * (Ts - s[2]) * dt for a, s in zip(g, b)])
        dH = float((enthalpy(T) - H0).sum() * rho * dx); res = dH - float(q.sum() * dx * dt) + sum(map(sum, flux)); self.T = T
        self.max_resid = max(self.max_resid, abs(res) / max(abs(dH), 1e3))
        return dict(top=flux[0], bot=flux[1], dH=dH, residual=res)

    def advance(self, seconds, top, bot, q_vol=0.0, dt=0.05, cb=None):
        n = max(1, int(np.ceil(seconds / dt - 1e-9))); d = seconds / n if seconds > 0 else 0; tt, bb = np.zeros(len(top)), np.zeros(len(bot)); H0 = self.Hm
        for i in range(n if d else 0):
            r = self.step(d, top, bot, q_vol); tt += r["top"]; bb += r["bot"]
            if cb: cb((i + 1) * d, self)
        return dict(top=tt, bot=bb, dH=(self.Hm - H0) * self.rho * self.h)

def biot(h_mm, htc, T): return htc * h_mm * 5e-4 / float(k_steel(T))
