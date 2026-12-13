#!/usr/bin/env python3
"""Hand estimates for the closed-tank discharge, V = 3508 m3 (P37, Leiva). CoolProp para-H2."""
import math
from CoolProp.CoolProp import PropsSI as P

F = "ParaHydrogen"
V, LF, HD, p0, TL = 3508.0, 0.90, 2.0, 1.2e5, 20.0
mdot, d_pipe = 2.31, 0.10226            # kg/s ; 4" Sch 40 inner diameter
g = 9.81

# --- geometry
D = (4 * V / (math.pi * HD)) ** (1 / 3); H = HD * D; R = D / 2; A = math.pi * R**2
print(f"GEOMETRY  D = {D:.3f} m  H = {H:.3f} m  R = {R:.3f} m  A_sec = {A:.1f} m2  "
      f"z_int = {LF*H:.2f} m  wetted area = {math.pi*D*H + 2*A:.0f} m2")

# --- state and masses
Tsat = P("T", "P", p0, "Q", 0, F); psat20 = P("P", "T", TL, "Q", 0, F)
rhoL = P("D", "T", TL, "P", p0, F); rhoV = P("D", "P", p0, "Q", 1, F)
hfg = P("H", "P", p0, "Q", 1, F) - P("H", "P", p0, "Q", 0, F)
VL, Vg0 = LF * V, (1 - LF) * V
mL, mV = VL * rhoL, Vg0 * rhoV
print(f"STATE     Tsat(1.2 bar) = {Tsat:.3f} K  psat(20 K) = {psat20/1e5:.4f} bar  "
      f"rhoL = {rhoL:.3f}  rhoV = {rhoV:.4f} kg/m3  hfg = {hfg/1e3:.1f} kJ/kg")
print(f"MASSES    liquid = {mL/1e3:.1f} t   vapour = {mV:.0f} kg   ullage V_g0 = {Vg0:.1f} m3")

# --- outflow
Q = mdot / rhoL; Ap = math.pi * d_pipe**2 / 4
print(f"OUTFLOW   Q = {Q:.5f} m3/s  u_pipe = {Q/Ap:.2f} m/s  interface drop = {Q/A*1e3:.3f} mm/s "
      f"({Q/A*3600:.2f} m/h)  full drain = {mL/mdot/3600:.1f} h")

# --- time to reach psat(20 K), no evaporation, no heat
r = p0 / psat20
for n, lab in ((1.0, "isothermal"), (5 / 3, "adiabatic, ideal gas gamma 5/3")):
    t = Vg0 * (r ** (1 / n) - 1) / Q
    print(f"T*        {lab:32s} t* = {t:7.0f} s = {t/60:5.1f} min")
rho0, s0 = P("D", "P", p0, "Q", 1, F), P("S", "P", p0, "Q", 1, F)
t_prev, p_prev = 0.0, p0
for t in range(0, 4001, 50):
    p = P("P", "D", mV / (Vg0 + Q * t), "S", s0, F)
    if p < psat20:
        tx = t_prev + (psat20 - p_prev) / (p - p_prev) * (t - t_prev)
        print(f"T*        {'isentropic, real (CoolProp)':32s} t* = {tx:7.0f} s = {tx/60:5.1f} min")
        break
    t_prev, p_prev = t, p

# --- pressure over a window, three bounds
print("WINDOW    t[s]   V_g[m3]  p_isoT[bar]  p_adiab5/3[bar]  p_isentropic_real[bar]")
for t in (60, 300, 600, 1200, 1800):
    Vg = Vg0 + Q * t
    print(f"          {t:5d}  {Vg:7.2f}   {p0*Vg0/Vg/1e5:.4f}       {p0*(Vg0/Vg)**(5/3)/1e5:.4f}"
          f"           {P('P','D',mV/Vg,'S',s0,F)/1e5:.4f}")

# --- what would hold the pressure
rhoVs = P("D", "P", psat20, "Q", 1, F)
need = Q * rhoV
print(f"HOLD p    vapour needed = {need*1e3:.1f} g/s  = {need*hfg/1e3:.1f} kW of latent heat (independent of tank size)")
alphaL = P("L", "T", TL, "P", p0, F) / (rhoL * P("C", "T", TL, "P", p0, F))
for t in (300, 1800):
    q1 = P("L", "T", TL, "P", p0, F) / math.sqrt(math.pi * alphaL * t)   # W/m2 per K of superheat
    print(f"INTERFACE transient conduction at t = {t} s: {q1:.2f} W/m2 per K -> x {A:.0f} m2 = {q1*A:.0f} W per K "
          f"of liquid superheat ({q1*A/hfg*1e3:.2f} g/s per K)")
Awall = math.pi * D * H + 2 * A
for pct in (0.1, 0.3, 1.0):
    Qext = pct / 100 * mL / 86400 * hfg
    print(f"HEAT LEAK boil-off {pct:.1f} %/day -> {Qext/1e3:.1f} kW ({Qext/Awall:.2f} W/m2, U ~ {Qext/Awall/278:.4f} W/m2K)")

# --- wall: hoop stress at the bottom (vacuum outside), Al 2219
p_bot = p0 + rhoL * g * LF * H
for t_w in (0.006, 0.012, 0.020):
    print(f"WALL      t = {t_w*1e3:.0f} mm: hoop stress p_bot R / t = {p_bot*R/t_w/1e6:.0f} MPa (p_bot = {p_bot/1e5:.3f} bar)")
