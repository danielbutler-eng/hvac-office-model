"""Python reference implementation of hvac_office_model.m, used to check the MATLAB numbers.
Same equations, same inputs. Run: python hvac_ref.py"""
import numpy as np

# ---------------------------------------------------------------- inputs
L_EW, L_NS, H = 80.0, 60.0, 12.0          # ft
WWR = 0.25
U_WALL, U_ROOF, U_WIN, SHGC = 0.064, 0.032, 0.38, 0.38   # Btu/h-ft2-F (assumed, zone 5 code-level)
ACH_INF = 0.25
PEOPLE_DENS = 5 / 1000                      # people/ft2 (ASHRAE 62.1 office default)
RP, RA = 5.0, 0.06                          # cfm/person, cfm/ft2 (ASHRAE 62.1 office)
Q_SENS_P, Q_LAT_P = 250.0, 200.0            # Btu/h per person
LPD, EPD = 0.8, 1.0                         # W/ft2
ALPHA_HO_WALL, ALPHA_HO_ROOF = 0.15, 0.30   # F-ft2-h/Btu (light walls, dark roof)
LAT, P_ATM = 41.98, 14.35                   # deg N; psia at ~673 ft
TO_COOL, TWB_COOL, DR = 92.0, 75.0, 18.0    # F: 0.4% DB, MCWB, assumed daily range
TO_HEAT = -10.0                             # F
TI_COOL, RH_I, TI_HEAT = 75.0, 0.50, 70.0
C_MASS_PER_FT2, H_INT = 15.0, 1.5           # Btu/F-ft2 floor ; Btu/h-ft2-F
AIR_MULT = 5.0                              # air + furnishings capacitance multiplier

A_floor = L_EW * L_NS
V = A_floor * H
facade_len = {"N": L_EW, "S": L_EW, "E": L_NS, "W": L_NS}
facade_az = {"N": 0.0, "E": 90.0, "S": 180.0, "W": 270.0}
A_win = {k: v * H * WWR for k, v in facade_len.items()}
A_wall = {k: v * H * (1 - WWR) for k, v in facade_len.items()}
A_win_tot, A_wall_tot, A_roof = sum(A_win.values()), sum(A_wall.values()), A_floor
n_people = PEOPLE_DENS * A_floor
cfm_inf = ACH_INF * V / 60
cfm_oa = RP * n_people + RA * A_floor
UA_wall, UA_roof, UA_win = U_WALL * A_wall_tot, U_ROOF * A_roof, U_WIN * A_win_tot


# ---------------------------------------------------------------- psychrometrics (IP)
def psat_psia(T_F):
    Tc = (T_F - 32) / 1.8
    return 0.61094 * np.exp(17.625 * Tc / (Tc + 243.04)) * 0.145038  # Magnus, kPa -> psia


def w_sat(T_F):
    ps = psat_psia(T_F)
    return 0.621945 * ps / (P_ATM - ps)


def w_from_wb(Tdb, Twb):
    ws = w_sat(Twb)
    return ((1093 - 0.556 * Twb) * ws - 0.240 * (Tdb - Twb)) / (1093 + 0.444 * Tdb - Twb)


def w_from_rh(Tdb, rh):
    pw = rh * psat_psia(Tdb)
    return 0.621945 * pw / (P_ATM - pw)


# ---------------------------------------------------------------- solar (simplified clear sky)
DR_FRAC = np.array([.87, .92, .96, .99, 1.0, .98, .91, .74, .55, .38, .23, .13,
                    .05, 0, 0, .06, .14, .24, .39, .50, .59, .68, .75, .82])  # hours 1..24


def solar(hour_solar, doy=202):
    """Irradiance (Btu/h-ft2) on each facade and the roof for solar time (h)."""
    decl = 23.45 * np.sin(np.radians(360 * (284 + doy) / 365))
    ha = 15 * (hour_solar - 12)
    la, de, h = map(np.radians, (LAT, decl, ha))
    sin_alt = np.sin(la) * np.sin(de) + np.cos(la) * np.cos(de) * np.cos(h)
    out = {k: 0.0 for k in list(facade_az) + ["roof"]}
    if sin_alt <= 0.01:
        return out
    alt = np.arcsin(sin_alt)
    cos_az = (np.sin(de) - sin_alt * np.sin(la)) / (np.cos(alt) * np.cos(la))
    az = np.degrees(np.arccos(np.clip(cos_az, -1, 1)))
    if ha > 0:
        az = 360 - az                                   # afternoon: sun in the west
    am = 1 / sin_alt
    dni = 1367 * 0.7 ** (am ** 0.678) * 0.317           # W/m2 -> Btu/h-ft2 (Meinel)
    ghi_dir = dni * sin_alt
    dhi = 0.1 * dni
    ghi = ghi_dir + dhi
    out["roof"] = ghi
    for k, faz in facade_az.items():
        cos_i = np.cos(alt) * np.cos(np.radians(az - faz))
        out[k] = dni * max(cos_i, 0) + dhi * 0.5 + 0.2 * ghi * 0.5
    return out


# ---------------------------------------------------------------- design loads (steady state)
def heating_design():
    dT = TI_HEAT - TO_HEAT
    return {"Walls": UA_wall * dT, "Roof": UA_roof * dT, "Windows": UA_win * dT,
            "Infiltration": 1.08 * cfm_inf * dT, "Ventilation": 1.08 * cfm_oa * dT}


def cooling_design():
    Wo, Wi = w_from_wb(TO_COOL, TWB_COOL), w_from_rh(TI_COOL, RH_I)
    dgr = (Wo - Wi) * 7000
    best = None
    for hr in range(1, 25):
        To = TO_COOL - DR * DR_FRAC[hr - 1]
        s = solar(hr - 0.5)
        walls = sum(U_WALL * A_wall[k] * (To + ALPHA_HO_WALL * s[k] - TI_COOL) for k in A_wall)
        roof = UA_roof * (To + ALPHA_HO_ROOF * s["roof"] - TI_COOL)
        wcond = UA_win * (To - TI_COOL)
        wsol = sum(SHGC * A_win[k] * s[k] for k in A_win)
        inf_s = 1.08 * cfm_inf * (To - TI_COOL)
        ven_s = 1.08 * cfm_oa * (To - TI_COOL)
        int_s = n_people * Q_SENS_P + (LPD + EPD) * A_floor * 3.412
        d = {"Walls": walls, "Roof": roof, "Window conduction": wcond, "Window solar": wsol,
             "Infiltration (sens)": inf_s, "Ventilation (sens)": ven_s, "Internal (sens)": int_s,
             "Infiltration (lat)": 0.68 * cfm_inf * dgr, "Ventilation (lat)": 0.68 * cfm_oa * dgr,
             "People (lat)": n_people * Q_LAT_P}
        tot = sum(d.values())
        if best is None or tot > best[0]:
            best = (tot, hr, d)
    return best, Wo * 7000, Wi * 7000


# ---------------------------------------------------------------- transient 2-node model
def simulate(season, setback, cap_cool, cap_heat, days=4, dt_min=1.0, start_hr=6.0):
    dt = dt_min / 60
    n = int(days * 24 / dt)
    C_air = AIR_MULT * 0.075 * 0.24 * V
    C_m = C_MASS_PER_FT2 * A_floor
    UA_int = H_INT * (A_wall_tot + A_roof + A_floor)
    Ta, Tm = (TI_COOL, TI_COOL) if season == "cool" else (TI_HEAT, TI_HEAT)
    t_out, Ta_out, Tm_out, Q_out, To_out = [], [], [], [], []
    for i in range(n):
        t = i * dt
        hod = t % 24
        occ = 7 <= hod < 18
        start = start_hr <= hod < 18
        if season == "cool":
            hr = int(hod) + 1
            frac = DR_FRAC[hr - 1] + (DR_FRAC[hr % 24] - DR_FRAC[hr - 1]) * (hod - int(hod))
            To = TO_COOL - DR * frac
            s = solar(hod)
        else:
            To, s = TO_HEAT, {k: 0.0 for k in list(facade_az) + ["roof"]}
        sol_win = sum(SHGC * A_win[k] * s[k] for k in A_win)
        Tsa_UA = sum(U_WALL * A_wall[k] * (To + ALPHA_HO_WALL * s[k]) for k in A_wall) + \
            UA_roof * (To + ALPHA_HO_ROOF * s["roof"])
        UA_opq = UA_wall + UA_roof
        frac_le = 1.0 if occ else 0.2
        q_int = (n_people * Q_SENS_P if occ else 0) + (LPD + EPD) * A_floor * 3.412 * frac_le
        oa = cfm_oa if occ else 0.0
        UA_air = UA_win + 1.08 * (cfm_inf + oa)
        if setback:
            sp_h, sp_c = (TI_HEAT, TI_COOL) if start else (60.0, 85.0)
        else:
            sp_h, sp_c = TI_HEAT, TI_COOL
        # gains to air excluding HVAC
        q_air = UA_air * (To - Ta) + UA_int * (Tm - Ta) + 0.3 * sol_win + 0.5 * q_int
        q_mass = (Tsa_UA - UA_opq * Tm) + UA_int * (Ta - Tm) + 0.7 * sol_win + 0.5 * q_int
        Ta_free = Ta + dt * q_air / C_air
        if Ta_free > sp_c:
            q_h = -min(C_air * (Ta_free - sp_c) / dt, cap_cool)
        elif Ta_free < sp_h:
            q_h = min(C_air * (sp_h - Ta_free) / dt, cap_heat)
        else:
            q_h = 0.0
        Ta = Ta_free + dt * q_h / C_air
        Tm = Tm + dt * q_mass / C_m
        t_out.append(t); Ta_out.append(Ta); Tm_out.append(Tm); Q_out.append(q_h); To_out.append(To)
    t, Q = np.array(t_out), np.array(Q_out)
    last = t >= (days - 1) * 24
    return dict(t=t[last] - (days - 1) * 24, Ta=np.array(Ta_out)[last], Tm=np.array(Tm_out)[last],
                Q=Q[last], To=np.array(To_out)[last], energy=np.sum(np.abs(Q[last])) * dt)


def hp_cap_frac(T):   # assumed cold-climate heat pump: 100% at 47F, 70% at 5F, 58% at -10F
    return np.interp(T, [-10, 5, 17, 47], [0.58, 0.70, 0.80, 1.00])


def hp_cop(T):
    return np.interp(T, [-10, 5, 17, 47], [1.6, 2.0, 2.5, 3.8])


if __name__ == "__main__":
    heat = heating_design()
    (ctot, chr_, cool), Wo_gr, Wi_gr = cooling_design()
    Hh = sum(heat.values())
    print(f"Floor {A_floor:.0f} ft2, people {n_people:.0f}, OA {cfm_oa:.0f} cfm, infil {cfm_inf:.0f} cfm")
    print(f"UA walls {UA_wall:.1f} roof {UA_roof:.1f} windows {UA_win:.1f}")
    print(f"Outdoor W {Wo_gr:.1f} gr/lb, indoor W {Wi_gr:.1f} gr/lb")
    print("HEATING", {k: round(v) for k, v in heat.items()}, "total", round(Hh))
    print("COOLING peak hour", chr_, {k: round(v) for k, v in cool.items()}, "total", round(ctot),
          f"= {ctot/12000:.2f} tons, sensible {sum(v for k,v in cool.items() if '(lat)' not in k):.0f}")
    big = 1e9
    for sb in (False, True):
        c = simulate("cool", sb, big, big)
        h = simulate("heat", sb, big, big)
        print(f"setback={sb}: cool peak {-c['Q'].min():.0f} at h{c['t'][c['Q'].argmin()]:.2f}, "
              f"cool energy {c['energy']/1e3:.0f} kBtu/day | heat peak {h['Q'].max():.0f} at "
              f"h{h['t'][h['Q'].argmax()]:.2f}, heat energy {h['energy']/1e3:.0f} kBtu/day")
    cap_hp_rated = Hh / hp_cap_frac(TO_HEAT)
    print("HP: cap frac at -10F", hp_cap_frac(TO_HEAT), "rated cap needed for no backup", round(cap_hp_rated))
