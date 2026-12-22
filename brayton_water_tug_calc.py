import math

SIGMA = 5.670374419e-8
G0 = 9.80665

def ht_radiator_area(q_w, t_in_k, t_out_k, phi=0.90, eps=0.85):
    """Точная геометрическая площадь двустороннего радиатора при линейном профиле T."""
    if t_in_k <= t_out_k:
        raise ValueError("T_in должно быть строго больше T_out")
    return (
        (q_w / (t_in_k - t_out_k))
        * (1.0 / (3.0 * 2.0 * phi * eps * SIGMA))
        * (1.0 / (t_out_k**3) - 1.0 / (t_in_k**3))
    )

def simulate_brayton_water_tug_v5_4(
    p_elec_mw=10.0,
    t1_k=550.0,
    t3_k=1500.0,
    p1_mpa=3.00,
    pi_c=2.2,
    pressure_loss=0.05,
    eta_c=0.86,
    eta_t=0.90,
    eps_reg=0.88,
    eta_mech_gen=0.94,
    gamma=1.667,
    cp_j_kg_k=519.6,
    pinch_dt_k=30.0,
    delta_t_hx_k=275.0,
    t_rad_lt_k=480.0,
    lt_waste_fraction=0.50,
    rad_emissivity=0.85,
    rad_view_factor=0.90,
    panel_specific_mass_kg_m2=12.0,
    reactor_alpha_kg_kw=1.65,
    thruster_mass_scale=1.00,
    eta_thruster=0.40,
    ve_m_s=40000.0,
    e_ion_mj_kg=120.0,
    burn_days=100.0,
):
    p2_mpa = p1_mpa * pi_c
    pi_t = pi_c * (1.0 - pressure_loss)
    exp_factor = (gamma - 1.0) / gamma

    t2_k = t1_k + (t1_k * (pi_c**exp_factor - 1.0)) / eta_c
    w_c_kj_kg = (cp_j_kg_k * (t2_k - t1_k)) / 1000.0

    t4_k = t3_k - eta_t * t3_k * (1.0 - 1.0 / (pi_t**exp_factor))
    w_t_kj_kg = (cp_j_kg_k * (t3_k - t4_k)) / 1000.0

    t2_reg_k = t2_k + eps_reg * (t4_k - t2_k)
    q_in_kj_kg = (cp_j_kg_k * (t3_k - t2_reg_k)) / 1000.0
    w_net_kj_kg = w_t_kj_kg - w_c_kj_kg

    if w_net_kj_kg <= 0:
        raise ValueError("Цикл Брайтона схлопнулся: полезная работа <= 0.")

    eta_therm = w_net_kj_kg / q_in_kj_kg
    eta_net = eta_therm * eta_mech_gen

    q_reactor_mw = p_elec_mw / eta_net
    q_rad_cycle_mw = q_reactor_mw - p_elec_mw
    m_dot_gas_kg_s = (p_elec_mw * 1e6) / (w_net_kj_kg * 1000.0 * eta_mech_gen)

    # Полный тепловой баланс (eta_thruster = P_jet / P_elec_total)
    q_thruster_waste_mw = p_elec_mw * (1.0 - eta_thruster)
    q_rad_lt_mw = q_thruster_waste_mw * lt_waste_fraction
    q_rad_ht_mw = q_rad_cycle_mw + (q_thruster_waste_mw - q_rad_lt_mw)

    # Точный интегральный расчёт ВТ-радиатора (Na/K)
    t_out_ht_k = t1_k - pinch_dt_k
    t_in_ht_k = t_out_ht_k + delta_t_hx_k
    area_ht_m2 = ht_radiator_area(
        q_rad_ht_mw * 1e6,
        t_in_ht_k,
        t_out_ht_k,
        phi=rad_view_factor,
        eps=rad_emissivity,
    )
    t_eff_ht_k = (
        (q_rad_ht_mw * 1e6)
        / (2.0 * rad_view_factor * rad_emissivity * SIGMA * area_ht_m2)
    ) ** 0.25

    # Расчёт НТ-радиатора (дифенил-дифенилоксидная эвтектика / NaK при 480 K)
    area_lt_m2 = (q_rad_lt_mw * 1e6) / (
        2.0 * rad_view_factor * rad_emissivity * SIGMA * (t_rad_lt_k**4)
    )
    area_total_geom_m2 = area_ht_m2 + area_lt_m2

    # Массовая сводка: панели + 0.5 т криокулеры + 1.2 т обвязка двух контуров
    m_reactor_brayton_t = (p_elec_mw * 1000.0 * reactor_alpha_kg_kw) / 1000.0
    m_radiator_complex_t = (
        (area_total_geom_m2 * panel_specific_mass_kg_m2) / 1000.0 + 0.50 + 1.20
    )
    # Щит (5.0) + ДУ/ВТСП (6.5) + Бак (2.5) + Ферма (7.0) + Кабели 10 МВт_э (1.0) = 22.0 т
    m_shield_thruster_struct_t = (
        22.00 + 0.10 * (q_reactor_mw - 38.46)
    ) * thruster_mass_scale
    m_dry_t = m_reactor_brayton_t + m_radiator_complex_t + m_shield_thruster_struct_t

    # Движитель и баллистика
    p_jet_w = p_elec_mw * 1e6 * eta_thruster
    e_specific_j_kg = 0.5 * (ve_m_s**2) + e_ion_mj_kg * 1e6
    m_dot_water_kg_s = p_jet_w / e_specific_j_kg
    thrust_n = m_dot_water_kg_s * ve_m_s
    isp_s = ve_m_s / G0

    burn_seconds = burn_days * 86400.0
    m_propellant_t = (m_dot_water_kg_s * burn_seconds) / 1000.0
    m_wet_t = m_dry_t + m_propellant_t
    delta_v_km_s = (ve_m_s / 1000.0) * math.log(m_wet_t / m_dry_t)

    return {
        "T4_K": round(t4_k, 1),
        "w_t_kJ_kg": round(w_t_kj_kg, 1),
        "w_net_kJ_kg": round(w_net_kj_kg, 1),
        "eta_therm_pct": round(eta_therm * 100.0, 2),
        "eta_net_pct": round(eta_net * 100.0, 2),
        "Q_reactor_MW": round(q_reactor_mw, 2),
        "Q_rad_total_MW": round(q_rad_ht_mw + q_rad_lt_mw, 2),
        "T_eff_HT_K": round(t_eff_ht_k, 1),
        "Area_HT_m2": round(area_ht_m2, 1),
        "Area_LT_m2": round(area_lt_m2, 1),
        "Area_total_geom_m2": round(area_total_geom_m2, 1),
        "m_reactor_brayton_t": round(m_reactor_brayton_t, 2),
        "m_radiator_complex_t": round(m_radiator_complex_t, 2),
        "m_shield_thruster_t": round(m_shield_thruster_struct_t, 2),
        "m_dry_t": round(m_dry_t, 2),
        "m_propellant_t": round(m_propellant_t, 3),
        "m_wet_t": round(m_wet_t, 2),
        "thrust_N": round(thrust_n, 1),
        "Isp_s": round(isp_s, 0),
        "delta_v_km_s": round(delta_v_km_s, 2),
    }

if __name__ == "__main__":
    scenarios = [
        (
            "Базовый канон Rev 5.4.1",
            {"reactor_alpha_kg_kw": 1.65, "thruster_mass_scale": 1.00},
        ),
        (
            "Консервативный сценарий",
            {"reactor_alpha_kg_kw": 2.23, "thruster_mass_scale": 1.071},
        ),
    ]
    for name, params in scenarios:
        res = simulate_brayton_water_tug_v5_4(**params)
        print(f"=== {name} ===")
        for key, val in res.items():
            print(f"  {key}: {val}")
        print()
