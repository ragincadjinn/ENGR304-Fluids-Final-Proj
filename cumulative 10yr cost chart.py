"""
ENGR 304 Final Project - Case B
Task 4: 10-year cost comparison and cumulative cost chart (standalone).

Inputs come from Task 3 (shaft power, motor rating) and the project price list.
Run:  python caseB_cumulative_cost_chart.py
"""

import os
import matplotlib.pyplot as plt

# ------------------------------- INPUTS -------------------------------
L_TOTAL = 2084.24          # ft, total pipe length (2,038.24 horizontal + 46 vertical)
FITTINGS = 730.0           # $: entrance 30 + 9x90 deg (45) + 2x45 deg (35) + gate 100 + check 125
CONTROL_VALVE = 250.0      # $: flow-control valve (all three designs need one)
HOURS_PER_YEAR = 10 * 200  # 10 hr/day x 200 days/yr = 2,000 hr/yr
PRICE_KWH = 0.12           # $/kWh
MOTOR_EFF = 0.90           # motor efficiency
YEARS = 10

Q_GPM = 300.0

# design: pipe $/ft, pump head at 300 GPM (ft) and efficiency read from the B&G curves (Task 3),
# rated motor hp (Task 3)
DESIGNS = {
    '4" pipe (3E, 11 in)': dict(pipe_cost=18, H_pump=116.9, eff=0.72, motor=15, color="#257de0"),
    '5" pipe (3AC, 7 in)': dict(pipe_cost=25, H_pump=42.3,  eff=0.79, motor=5,  color="#f47230"),
    '6" pipe (4AC, 5 in)': dict(pipe_cost=32, H_pump=15.4,  eff=0.65, motor=2,  color="#00b894"),
}
for d in DESIGNS.values():
    d["bhp"] = Q_GPM * d["H_pump"] / (3960 * d["eff"])   # shaft power, hp (water, SG = 1)
# ----------------------------------------------------------------------


def costs(d):
    pipe = d["pipe_cost"] * L_TOTAL
    pump = 1500 + 350 * d["motor"]                     # pump + motor priced on rated hp
    initial = pipe + FITTINGS + CONTROL_VALVE + pump
    kw = d["bhp"] * 0.7457 / MOTOR_EFF                 # electrical kW from actual shaft power
    annual = kw * HOURS_PER_YEAR * PRICE_KWH           # $/yr
    return dict(pipe=pipe, pump=pump, initial=initial, kw=kw,
                kwh=kw * HOURS_PER_YEAR, annual=annual, total=initial + YEARS * annual)


# --------------------------- cost table ---------------------------
print(f"{'Design':<22}{'BHP':>7}{'Initial $':>11}{'kW':>7}{'kWh/yr':>9}{'Elec $/yr':>11}{'10-yr $':>11}")
for name, d in DESIGNS.items():
    c = costs(d)
    print(f"{name:<22}{d['bhp']:>7.2f}{c['initial']:>11,.0f}{c['kw']:>7.2f}{c['kwh']:>9,.0f}"
          f"{c['annual']:>11,.0f}{c['total']:>11,.0f}")

# ------------------------ cumulative cost chart ------------------------
years = list(range(0, YEARS + 1))
fig, ax = plt.subplots(figsize=(8, 5.2), dpi=150)
for name, d in DESIGNS.items():
    c = costs(d)
    cumulative = [c["initial"] + c["annual"] * y for y in years]
    ax.plot(years, cumulative, color=d["color"], lw=2, marker="o", ms=4, label=name)
    ax.annotate(f"${cumulative[-1]:,.0f}", (YEARS, cumulative[-1]), xytext=(6, -3),
                textcoords="offset points", fontsize=9, color="#191919")

ax.set_xlabel("Year of operation")
ax.set_ylabel("Cumulative cost ($)")
ax.set_title("Case B: 10-year cumulative cost (installed cost + electricity)",
             loc="left", fontsize=12)
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"${v/1000:,.0f}k"))
ax.set_xlim(0, YEARS + 1.6)
ax.set_xticks(years)
ax.grid(color="#e6e6e6", lw=0.8)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
ax.legend(frameon=False, loc="lower right")
fig.tight_layout()

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "caseB_cumulative_cost.png")
fig.savefig(out)
print(f"\nSaved plot: {out}")
plt.show()
