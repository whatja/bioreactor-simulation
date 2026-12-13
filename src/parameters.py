from dataclasses import dataclass # Dataclass is a convenient way to initialize a class


@dataclass(frozen=True)
class BioreactorParams:
    # The various Growth and death kinetics of Chinese Hamster Ovary cells
    mu_max: float = 0.035     # 1/hr maximum growth rate)
    K_S: float = 0.015      # g/L Half-Saturation Glucose Monod Constant
    K_iL: float = 10        # g/L Lactate inhibition Monod constant
    k_d: float = 0.01        # 1/hr specific death rate

    # Yield Constant
    Y_XS: float = 4e8       # cells/g Glucose growth associated coefficient
    q_L: float = 0.02       # pmol/cell/hr
    q_Lcons: float = 0.01   # pmol/cell/hr

    # mAB productivity (Luedeking-Piret)
    alpha: float = 0.01  # range: 10-30 pg/cell (growth-associated, or production influenced as biomass grows)
    beta: float = 0.3    # range: 0.3-1.5 mg/cell/hr (non-growth-associated, or production influenced by static biomass)

    # Feed Values
    F: float = 3/336     # L/hr
    S_feed: float = 50    # g/L, concentrated glucose feed

    # Initial Conditions: [V0, X0, S0, L0, P0]
    y0: tuple[float, ...] = (1.0, 0.3, 6.0, 0.0, 0.0)
    tspan: tuple[float, float] = (0, 336)
