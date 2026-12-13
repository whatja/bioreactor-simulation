from parameters import BioreactorParams
from scipy.integrate import solve_ivp
import numpy as np
import matplotlib.pyplot as plt

def bioreactor_odes(t: float, y: np.ndarray, p: BioreactorParams) -> list[float]:
    V, X, S, L, P = y

    # Prevent values S and L from becoming negative
    S_pos = max(S, 0.0)
    L_pos = max(L, 0.0)

    # Kinetic rate expressions and other terms
    mu = p.mu_max * S_pos / (S_pos + p.K_S) * p.K_iL / (p.K_iL + L_pos) # growth rate
    qs = mu / p.Y_XS # Glucose uptake rate
    qp = p.alpha * mu + p.beta # mAb productivity
    dilution = p.F / V

    # Differential equations
    dV_dt = p.F
    dX_dt = (mu - p.k_d) * X - dilution * X
    dS_dt = -qs * X + dilution * (p.S_feed - S_pos)
    dL_dt = p.q_L * X - p.q_Lcons * X - dilution * L_pos
    dP_dt = qp * X - dilution * P

    return [dV_dt, dX_dt, dS_dt, dL_dt, dP_dt]

def run_simulation(p: BioreactorParams, num_points: int = 336):
    t_eval = np.linspace(p.tspan[0], p.tspan[1], num_points)
    sol = solve_ivp(
        fun=lambda t, y: bioreactor_odes(t, y, p),
        t_span=p.tspan,
        y0=p.y0, # Vector of initial conditions
        t_eval=t_eval,
        method="RK45", # The numerical method used
        rtol=1e-6,
        atol=1e-9,
    )
    if not sol.success:
        raise RuntimeError(f"ODE solver failed: {sol.message}")
    return sol

def plot_results(sol) -> None:
    t = sol.t
    V, X, S, L, P = sol.y

    fig, axes = plt.subplots(3, 2, figsize=(10, 7), sharex=True)

    axes[0, 0].plot(t, V, label="Volume")
    axes[0, 0].set_ylabel("L")
    axes[0, 0].set_title("Volume")
    axes[0, 0].grid(True)

    axes[0, 1].plot(t, X, label="Cell Density")
    axes[0, 1].set_ylabel("10^6 cells/L")
    axes[0, 1].set_title("Biomass")
    axes[0, 1].grid(True)

    axes[1, 0].plot(t, S, label="Glucose Concentration")
    axes[1, 0].set_ylabel("g/L")
    axes[1, 0].set_title("Glucose")
    axes[1, 0].grid(True)

    axes[1, 1].plot(t, L, label="Lactate Concentration")
    axes[1, 1].set_ylabel("mMol/L")
    axes[1, 1].set_title("Lactate")
    axes[1, 1].grid(True)
    axes[1, 1].tick_params(labelbottom=True)
    axes[1, 1].set_xlabel("Hours")

    axes[2, 0].plot(t, P, label="Product Produced")
    axes[2, 0].set_ylabel("mg/L")
    axes[2, 0].set_title("mAb Productivity")
    axes[2, 0].grid(True)
    axes[2, 0].set_xlabel("Hours")

    axes[2, 1].set_visible(False)

    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    params = BioreactorParams()
    solution = run_simulation(params)
    plot_results(solution)

