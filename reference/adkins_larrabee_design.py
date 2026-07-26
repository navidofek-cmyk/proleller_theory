#!/usr/bin/env python3
# Aerodynamická (vrtulová) část vytažená z tvého akustického skriptu.
# = Adkins & Liebeck 1994 / Larrabee optimum design (eq. 16,17,20).
# Zahozena celá akustika (Farassat 1A, retardovaný cas, FFT).
import numpy as np

# --- vstupy (1:1 z tvého skriptu) ---
V     = 40.0                 # voo [m/s]
P     = 132200.0             # vykon [W]
nsec  = 2100/60.0            # ot/s
omega = 2*np.pi*nsec
B     = 2
rho   = 1.225
a0    = 340.0
rHub, rTip = 0.05, 1.05
R     = rTip
nR    = 17
r     = np.linspace(rHub, rTip, nR)

DL    = 0.015                # eps = cd/cl (drag-to-lift)
cl    = 0.5                  # navrhove cl (const po rozpeti)
alfa  = 4.0                  # uhel nabehu [deg], const

Pc  = 2*P/(rho*V**3*np.pi*R**2)      # power coefficient (Adkins eq 9)
lam = V/(omega*R)                    # lambda = V/(omega R)

zeta = 0.1
for it in range(10):
    ksi  = r/R
    phit = np.arctan(lam*(1 + zeta/2))          # tip flow angle
    phi  = np.arctan(np.tan(phit)/ksi)          # local flow angle
    f    = B/2*(1 - ksi)/np.sin(phit)
    F    = 2/np.pi*np.arccos(np.clip(np.exp(-f), 0, 1))   # Prandtl tip loss
    x    = omega*r/V
    a    = zeta/2*np.cos(phi)**2*(1 - DL*np.tan(phi))     # axial interference
    ap   = zeta/(2*x)*np.cos(phi)*np.sin(phi)*(1 + DL/np.tan(phi))
    a[-1] = 0.0; ap[-1] = 0.0
    W    = V*(1 + a)/np.sin(phi)                 # local resultant velocity
    G    = F*x*np.sin(phi)*np.cos(phi)           # circulation function
    chord = 4*np.pi*lam*G*V*R*zeta/(cl*B*W)      # designed chord (eq 17)
    beta  = phi*180/np.pi + alfa                 # designed twist [deg]
    dI1 = 4*G*ksi*(1 - DL*np.tan(phi))           # eq 16a
    dI2 = lam*(dI1/(2*ksi))*(1 + DL/np.tan(phi))*np.sin(phi)*np.cos(phi)  # 16b
    dJ1 = 4*G*ksi*(1 + DL/np.tan(phi))
    dJ2 = (dJ1/2)*(1 - DL*np.tan(phi))*np.cos(phi)**2
    I1 = np.trapz(dI1, ksi); I2 = np.trapz(dI2, ksi)
    J1 = np.trapz(dJ1, ksi); J2 = np.trapz(dJ2, ksi)
    zeta = -J1/(2*J2) + np.sqrt((J1/(2*J2))**2 + Pc/J2)   # eq 20 (dan vykon)

Tc  = I1*zeta - I2*zeta**2                        # thrust coefficient
T   = 0.5*Tc*rho*V**2*np.pi*R**2                  # thrust [N]
eta = Tc/Pc                                       # efficiency
Q   = P/omega
J   = V/(nsec*(2*R))                              # advance ratio (spravne, 2R)

print(f"  vstup : V={V} m/s, P={P/1000:.1f} kW, {B} listy, R={R} m, {nsec:.1f} ot/s")
print(f"  design: cl={cl}, alfa={alfa} deg, eps=cd/cl={DL}")
print(f"  ----------------------------------------------------")
print(f"  zeta (displacement)   = {zeta:.4f}")
print(f"  advance ratio J       = {J:.3f}")
print(f"  Tc / Pc               = {Tc:.4f} / {Pc:.4f}")
print(f"  TAH   T               = {T:8.1f} N")
print(f"  ucinnost eta          = {eta:8.4f}")
print(f"  kroutici moment Q     = {Q:8.1f} N.m")
print(f"  tipMach               = {np.sqrt(V**2+(omega*R)**2)/a0:.3f}")
print(f"  ----------------------------------------------------")
print(f"  navrzena geometrie (r/R, chord[m], beta[deg]):")
for i in range(0, nR, 2):
    print(f"    {ksi[i]:.2f}   c={chord[i]:.4f}   beta={beta[i]:6.2f}")

# --- vypis pro C++ cross-check ---
print("\n// C++ arrays:")
print("const std::vector<double> xi_d = {" + ", ".join(f"{v:.4f}" for v in ksi) + "};")
print("const std::vector<double> c_d  = {" + ", ".join(f"{v:.4f}" for v in chord) + "};")
print("const std::vector<double> b_d  = {" + ", ".join(f"{v:.4f}" for v in beta) + "};")
