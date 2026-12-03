"""
ENGR 304 Final Project - Case B (Fleur-de-lis Fountain, UL Quad)
Task 2: System modeling - system head equation, gravity check, three pipe diameters,
system curves (10-150 % of design flow).

Units: US customary (ft, s, lbf). Water properties converted from the given SI values.

Energy equation, point 1 = reservoir free surface, point 2 = nozzle exit (free jet):
    p1/gamma + V1^2/2g + z1 + h_pump = p2/gamma + V2^2/2g + z2 + h_L
    p1 = p2 = 0 (gauge, both open to atmosphere), V1 ~ 0 (large reservoir)
    => h_pump = (z2 - z1) + Vj^2/2g + h_L

Ideal nozzle (fixed area) sized so that at Q_design the jet rises H_jet:
    Vj,d = sqrt(2 g H_jet)        A_n = Q_d / Vj,d
    at any Q:  Vj^2/2g = H_jet * (Q/Q_d)^2

Pipe losses:
    h_L = (f L/D + sum K) * V^2/2g,   V = Q/A_pipe

System head equation:
    h_sys(Q) = (z2 - z1) + [ H_jet/Q_d^2 + (f(Q) L/D + sum K) / (2 g A^2) ] * Q^2
             = -42 ft + (...)Q^2
"""

import math
import matplotlib.pyplot as plt

# =========================== INPUTS (edit these) ===========================
Q_GPM      = 300.0     # design flow
H_JET      = 40.0      # ft, vertical jet height above nozzle
Z1         = 45.0      # ft, reservoir water surface above ground
Z2         = 3.0       # ft, nozzle exit above ground (equal ground elevations assumed)

# Route segments, numbered from the Quad (fountain) toward Rougeou Hall
# (water flows the opposite way, Rougeou -> Quad). Measured with Google Maps.
# (segment, length ft, orientation, fitting at the Rougeou-side end of the segment)
SEGMENTS = [
    ("V1", 6.00,   "vertical riser, 3 ft below grade -> nozzle 3 ft above grade", None),
    ("1",  128.75, "horizontal, from below fountain",                             "90"),
    ("2",  268.15, "horizontal",                                                  "45"),
    ("3",  204.84, "horizontal, crosses E St Mary Blvd",                          "45"),
    ("4",  923.75, "horizontal, along Rex St",                                    "90"),
    ("5",  254.55, "horizontal",                                                  "90"),
    ("6",  248.20, "horizontal, to Rougeou Hall (3 ft below grade)",              None),
    ("V2", 5.00,   "vertical, pump centerline (2 ft above grade) -> 3 ft below grade", None),
    ("V3", 35.00,  "vertical drop down exterior wall, roof run -> pump centerline", None),
    ("R",  10.00,  "horizontal roof run, tank bottom outlet -> roof edge",        None),
]
# Vertical-plane 90 deg elbows (not visible on the plan-view route map):
#   0a. tank bottom outlet (pipe exits downward) -> horizontal roof run
#   0b. left roof edge -> down the exterior wall
#   1. bottom of 45 ft roof drop -> horizontal into pump suction (at grade)
#   2. after pump/valves -> turn down
#   3. bottom of 3 ft drop -> horizontal buried run (joins segment 6)
#   4. end of segment 1 -> up into 6 ft riser to nozzle
N_90_VERTICAL = 6

L_HORIZ = sum(s[1] for s in SEGMENTS if not s[0].startswith("V"))   # 2,028.24 ft
L_VERT  = sum(s[1] for s in SEGMENTS if s[0].startswith("V"))       # 54 ft
N_90    = sum(1 for s in SEGMENTS if s[3] == "90") + N_90_VERTICAL  # 5
N_45    = sum(1 for s in SEGMENTS if s[3] == "45")                  # 2
PUMPED     = True      # adds swing check valve (K = 2.0); set False for gravity-only

EPS_FT     = 0.00015   # commercial steel roughness, ft
RHO_SI     = 998.0     # kg/m^3
MU_SI      = 1.00e-3   # Pa*s

DIAMETERS_IN = [3, 4, 5, 6, 8]   # full catalog (tabulated)
PLOT_IN      = [4, 5, 6]         # three diameters evaluated / plotted
# ==========================================================================

G       = 32.174                       # ft/s^2
GPM2CFS = 0.13368055 / 60.0            # 1 gal = 0.13368 ft^3
NU_FT2S = (MU_SI / RHO_SI) * 10.7639   # m^2/s -> ft^2/s  (= 1.079e-5)

K = {"entrance": 0.50, "elbow90": 0.90, "elbow45": 0.40, "gate": 0.15, "check": 2.0}
L_TOTAL = L_HORIZ + L_VERT
SUM_K = (K["entrance"] + N_90 * K["elbow90"] + N_45 * K["elbow45"]
         + K["gate"] + (K["check"] if PUMPED else 0.0))
DZ = Z2 - Z1                           # -42 ft
QD_CFS = Q_GPM * GPM2CFS


def colebrook(Re, rel_rough):
    """Darcy friction factor. Laminar: 64/Re. Turbulent: Colebrook solved by
    fixed-point iteration, seeded with Swamee-Jain."""
    if Re < 2300:
        return 64.0 / Re
    f = 0.25 / math.log10(rel_rough / 3.7 + 5.74 / Re**0.9) ** 2   # Swamee-Jain seed
    for _ in range(50):
        f_new = (-2.0 * math.log10(rel_rough / 3.7 + 2.51 / (Re * math.sqrt(f)))) ** -2
        if abs(f_new - f) < 1e-10:
            break
        f = f_new
    return f_new


def nozzle():
    Vj = math.sqrt(2 * G * H_JET)
    An = QD_CFS / Vj
    Dn_in = math.sqrt(4 * An / math.pi) * 12
    return Vj, An, Dn_in


def analyze(D_in, Q_gpm):
    """Return dict of all hydraulic quantities for pipe D_in at flow Q_gpm."""
    D = D_in / 12.0
    A = math.pi * D**2 / 4
    Q = Q_gpm * GPM2CFS
    V = Q / A
    Re = V * D / NU_FT2S
    f = colebrook(Re, EPS_FT / D)
    vh = V**2 / (2 * G)                       # pipe velocity head
    h_major = f * (L_TOTAL / D) * vh
    h_minor = SUM_K * vh
    h_jet = H_JET * (Q_gpm / Q_GPM) ** 2      # Vj^2/2g at this flow (fixed nozzle)
    h_sys = DZ + h_jet + h_major + h_minor
    return dict(D_in=D_in, Q_gpm=Q_gpm, V=V, Re=Re, eD=EPS_FT / D, f=f, vh=vh,
                h_major=h_major, h_minor=h_minor, h_L=h_major + h_minor,
                h_jet=h_jet, h_sys=h_sys)


def gravity_flow(D_in):
    """Flow (GPM) the system delivers by gravity alone (no pump, no check valve):
    solve h_sys(Q) = 0 by bisection."""
    global SUM_K
    saved = SUM_K
    SUM_K = saved - (K["check"] if PUMPED else 0.0)
    lo, hi = 1.0, 3000.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if analyze(D_in, mid)["h_sys"] > 0:
            hi = mid
        else:
            lo = mid
    SUM_K = saved
    return 0.5 * (lo + hi)


# ============================ TASK 3: PUMP SELECTION ============================
# Pump curves read from Bell & Gossett Series 1510 curve booklet B-260G (1,750 RPM).
# Head values (ft) were read from the published curve for the selected impeller.
# Efficiency and next-smaller-impeller head are read at the 300 GPM design flow.
PUMPS = {
    4: dict(model="3E", page=11, impeller='11 in',
            Q=[0, 50, 100, 150, 200, 250, 300, 350, 400, 450, 500, 550, 600, 650],
            H=[125.5, 124.8, 123.9, 122.6, 121.1, 119.3, 116.9, 113.9, 110.0, 105.0,
               98.9, 91.5, 83.4, 75.0],
            eff=0.72, smaller='10-1/2 in', H_smaller=106.1),
    5: dict(model="3AC", page=5, impeller='7 in',
            Q=[0, 50, 100, 150, 200, 250, 280, 300, 320, 350, 400, 450, 500, 535],
            H=[47.0, 47.0, 47.0, 46.9, 46.4, 44.9, 43.3, 42.3, 41.0, 38.9, 34.2, 28.3,
               20.5, 15.5],
            eff=0.79, smaller='6.5 in', H_smaller=32.8),
    6: dict(model="4AC", page=5, impeller='5 in',
            Q=[0, 50, 100, 150, 200, 250, 280, 300, 320, 350, 400, 450, 490],
            H=[19.9, 19.9, 19.9, 19.3, 18.4, 17.0, 16.3, 15.4, 14.6, 13.6, 12.2, 10.5, 9.0],
            eff=0.65, smaller="none (smallest impeller)", H_smaller=None),
}
MOTOR_HP = [1, 1.5, 2, 3, 5, 7.5, 10, 15, 20, 25, 30, 40, 50]


def interp(x, xs, ys):
    """Linear interpolation inside the published curve (no extrapolation)."""
    if x < xs[0] or x > xs[-1]:
        raise ValueError(f"Q = {x:.1f} GPM is outside the published curve range")
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            t = (x - xs[i]) / (xs[i + 1] - xs[i])
            return ys[i] + t * (ys[i + 1] - ys[i])


def pump_head(D_in, Q):
    pd = PUMPS[D_in]
    return interp(Q, pd["Q"], pd["H"])


def natural_point(D_in):
    """Natural operating point: pump curve meets system curve (no control valve)."""
    pd = PUMPS[D_in]
    lo, hi = pd["Q"][1], pd["Q"][-1]
    g = lambda q: pump_head(D_in, q) - analyze(D_in, q)["h_sys"]
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    q = 0.5 * (lo + hi)
    return q, pump_head(D_in, q)


def design_point(D_in):
    """Operation at 300 GPM with a flow-control valve absorbing the excess head."""
    pd = PUMPS[D_in]
    r = analyze(D_in, Q_GPM)
    Hp = pump_head(D_in, Q_GPM)
    h_valve = Hp - r["h_sys"]
    K_valve = h_valve / r["vh"]
    bhp = Q_GPM * Hp / (3960 * pd["eff"])          # water, SG = 1
    motor = next(m for m in MOTOR_HP if m >= bhp)
    return dict(H_req=r["h_sys"], H_pump=Hp, h_valve=h_valve, K_valve=K_valve,
                eff=pd["eff"], bhp=bhp, motor=motor)


if __name__ == "__main__":
    Vj, An, Dn_in = nozzle()
    print("=" * 78)
    print("CASE B - INPUT SUMMARY")
    print(f"  Q_design = {Q_GPM:.0f} GPM = {QD_CFS:.4f} ft^3/s")
    print(f"  nu = {NU_FT2S:.4e} ft^2/s   eps = {EPS_FT} ft")
    print("\n  ROUTE SEGMENTS (numbered from the Quad)")
    print(f"  {'Seg':>4}{'Length ft':>11}  {'Fitting at end':<15}Description")
    for name, length, desc, fit in SEGMENTS:
        fit_txt = f"{fit} deg elbow" if fit else "-"
        print(f"  {name:>4}{length:>11.2f}  {fit_txt:<15}{desc}")
    print(f"  {'':>4}{'':>11}  + {N_90_VERTICAL} x 90 deg elbows at the vertical-to-horizontal turns")
    print(f"  Horizontal = {L_HORIZ:.2f} ft, vertical = {L_VERT:.2f} ft")
    print(f"  Elbows: {N_90} x 90 deg, {N_45} x 45 deg\n")
    print(f"  L_total = {L_HORIZ:.2f} + {L_VERT:.2f} = {L_TOTAL:.2f} ft")
    print(f"  Sum K = 0.50 + {N_90}(0.90) + {N_45}(0.40) + 0.15"
          f"{' + 2.0' if PUMPED else ''} = {SUM_K:.2f}")
    print(f"  dz = z2 - z1 = {DZ:.0f} ft")
    print(f"  Nozzle: Vj = {Vj:.2f} ft/s, A_n = {An:.5f} ft^2, D_n = {Dn_in:.3f} in")
    print(f"  Jet term at design flow Vj^2/2g = {H_JET:.1f} ft")
    print(f"  => h_sys(Q_d) = {DZ:.0f} + {H_JET:.0f} + h_L = {DZ + H_JET:.0f} + h_L")

    print("\n" + "=" * 78)
    print("GRAVITY CHECK: gravity works only if h_L(300 GPM, no check valve) <= "
          f"{-(DZ + H_JET):.0f} ft")
    print(f"{'D (in)':>7}{'h_L @300 (ft)':>15}{'gravity Q (GPM)':>18}{'works?':>9}")
    for D_in in DIAMETERS_IN:
        Qg = gravity_flow(D_in)
        saved = SUM_K
        SUM_K = saved - (K["check"] if PUMPED else 0.0)
        hL = analyze(D_in, Q_GPM)["h_L"]
        SUM_K = saved
        print(f"{D_in:>7}{hL:>15.2f}{Qg:>18.1f}{'YES' if Qg >= Q_GPM else 'NO':>9}")

    print("\n" + "=" * 78)
    print("PUMPED SYSTEM AT DESIGN FLOW (300 GPM)")
    hdr = (f"{'D':>3}{'V ft/s':>8}{'Re':>10}{'e/D':>10}{'f':>8}{'V2/2g':>8}"
           f"{'h_maj':>8}{'h_min':>8}{'h_L':>8}{'H_req ft':>10}")
    print(hdr)
    for D_in in DIAMETERS_IN:
        r = analyze(D_in, Q_GPM)
        print(f"{D_in:>3}{r['V']:>8.2f}{r['Re']:>10.0f}{r['eD']:>10.6f}{r['f']:>8.4f}"
              f"{r['vh']:>8.3f}{r['h_major']:>8.2f}{r['h_minor']:>8.2f}"
              f"{r['h_L']:>8.2f}{r['h_sys']:>10.2f}")

    # ---------------- system curves, 10-150 % of design flow ----------------
    flows = [Q_GPM * p / 100 for p in range(10, 151, 5)]
    colors = ["#257de0", "#f47230", "#00b894"]
    fig, ax = plt.subplots(figsize=(8, 5.2), dpi=150)
    for D_in, c in zip(PLOT_IN, colors):
        H = [analyze(D_in, q)["h_sys"] for q in flows]
        ax.plot(flows, H, color=c, lw=2, label=f'{D_in}" pipe')
        Hd = analyze(D_in, Q_GPM)["h_sys"]
        ax.plot(Q_GPM, Hd, "o", ms=8, color=c, mec="white", mew=2, zorder=5)
        ax.annotate(f"{Hd:.1f} ft", (Q_GPM, Hd), xytext=(8, 4),
                    textcoords="offset points", fontsize=9, color="#191919")
    ax.axhline(0, color="#666666", lw=1)
    ax.axvline(Q_GPM, color="#666666", lw=1, ls="--")
    ax.text(Q_GPM + 4, ax.get_ylim()[0] + 3, "design 300 GPM", fontsize=8, color="#666666")
    ax.set_xlabel("Flow rate, Q (GPM)")
    ax.set_ylabel("Required pump head, H (ft)")
    ax.set_title("Case B system curves (commercial steel)", loc="left", fontsize=12)
    ax.grid(color="#e6e6e6", lw=0.8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(frameon=False)
    fig.tight_layout()
    import os
    out_png = os.path.join(os.path.dirname(os.path.abspath(__file__)), "caseB_system_curves.png")
    fig.savefig(out_png)
    print(f"\nSaved plot: {out_png}")

    # ------------------------------ Task 3 output ------------------------------
    print("\n" + "=" * 78)
    print("TASK 3 - PUMP SELECTION (B&G Series 1510, 1,750 RPM)")
    hdr = (f"{'Pipe':>5}{'Pump':>6}{'Imp.':>8}{'Q_nat':>8}{'H_nat':>8}{'H_req':>8}"
           f"{'H_pump':>8}{'h_valve':>9}{'K_valve':>9}{'eff':>6}{'BHP':>7}{'Motor':>7}")
    print(hdr)
    for D_in in PLOT_IN:
        pd = PUMPS[D_in]; qn, hn = natural_point(D_in); dp = design_point(D_in)
        print(f'{D_in:>4}"{pd["model"]:>6}{pd["impeller"]:>8}{qn:>8.1f}{hn:>8.1f}'
              f'{dp["H_req"]:>8.1f}{dp["H_pump"]:>8.1f}{dp["h_valve"]:>9.2f}'
              f'{dp["K_valve"]:>9.2f}{dp["eff"]*100:>5.0f}%{dp["bhp"]:>7.2f}{dp["motor"]:>6} hp')
        if pd["H_smaller"] is not None:
            print(f'        next smaller impeller ({pd["smaller"]}) gives {pd["H_smaller"]:.1f} ft '
                  f'< {dp["H_req"]:.1f} ft required -> not enough head')

    fig3, axes = plt.subplots(1, 3, figsize=(14, 4.6), dpi=150)
    for ax, D_in, c in zip(axes, PLOT_IN, colors):
        pd = PUMPS[D_in]; qn, hn = natural_point(D_in); dp = design_point(D_in)
        qs = [q for q in range(30, int(pd["Q"][-1]) + 1, 5)]
        ax.plot(pd["Q"], pd["H"], color="#191919", lw=2,
                label=f'{pd["model"]} pump, {pd["impeller"]} impeller')
        ax.plot(qs, [analyze(D_in, q)["h_sys"] for q in qs], color=c, lw=2,
                label=f'{D_in}" system curve')
        # throttled system curve: control valve K added so it passes through pump at 300 GPM
        Kv = dp["K_valve"]
        thr = [analyze(D_in, q)["h_sys"] + Kv * analyze(D_in, q)["vh"] for q in qs]
        ax.plot(qs, thr, color=c, lw=1.5, ls="--", label=f"with control valve (K = {Kv:.1f})")
        ax.plot(qn, hn, "o", ms=8, color="#191919", mec="white", mew=2, zorder=5)
        ax.annotate(f"natural\n{qn:.0f} GPM, {hn:.1f} ft", (qn, hn), xytext=(10, 6),
                    textcoords="offset points", fontsize=8)
        ax.plot(Q_GPM, dp["H_pump"], "s", ms=7, color=c, mec="white", mew=2, zorder=6)
        ax.annotate(f"design\n300 GPM, {dp['H_pump']:.1f} ft", (Q_GPM, dp["H_pump"]),
                    xytext=(-80, -30), textcoords="offset points", fontsize=8)
        ax.set_xlim(0, pd["Q"][-1]); ax.set_ylim(0, max(pd["H"]) * 1.25)
        ax.set_title(f'{D_in}" pipe - B&G {pd["model"]}', loc="left", fontsize=11)
        ax.set_xlabel("Flow rate, Q (GPM)"); ax.grid(color="#e6e6e6", lw=0.8)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.legend(frameon=True, framealpha=0.95, edgecolor="none", fontsize=7.5, loc="lower left")
    axes[0].set_ylabel("Head, H (ft)")
    fig3.tight_layout()
    out3 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "caseB_pump_operating_points.png")
    fig3.savefig(out3)
    print(f"Saved plot: {out3}")

    plt.show()   # opens the plot windows
