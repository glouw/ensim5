#include "ensim.hh"

#include <array>
#include <numbers>
#include <chrono>
#include <cmath>
#include <mutex>
#include <cassert>
#include <atomic>
#include <thread>
#include <cstdint>
#include <vector>
#include <limits>

#define fn __attribute__((used))

namespace ensim_n {

constexpr size_t g_cacheline_size = std::hardware_destructive_interference_size;
constexpr double g_dt_s = 1.0 / g_sample_rate_hz;
constexpr double g_pi_r = std::numbers::pi_v<double>;
constexpr double g_otto_cycle_r = 4.0 * g_pi_r;
constexpr double g_otto_intake_cycle_r = 0.0 * g_pi_r;
constexpr double g_otto_combustion_cycle_r = 2.0 * g_pi_r;
constexpr double g_otto_exhaust_cycle_r = 3.0 * g_pi_r;
constexpr double g_ambient_temperature_k = 300.0;
constexpr double g_ambient_pressure_pa = 132'800.0;
constexpr double g_ambient_density_kg_per_m3 = 1.22453421;
constexpr double g_ambient_speed_of_sound_m_per_s = 403.328774;
constexpr double g_gamma = 1.5;
constexpr double g_cv_j_per_kg_k = 722.996;
constexpr double g_specific_gas_constant_j_per_kg_k = 361.498;
constexpr double g_energy_octane_j_per_kg = 47.9e6;
constexpr double g_stoich_air_fuel_ratio = 14.7;

using std::sin, std::cos, std::fmax, std::fmin, std::log, std::sqrt, std::trunc, std::exp, std::fabs, std::abs, std::llround, std::min, std::max;

template<typename T>
fn inline T clamper(const T value, const T lower, const T upper)
{
    return fmax(fmin(value, upper), lower);
}

template<typename T>
fn inline T modulos(const T value, const T by)
{
    return value - trunc(value / by) * by;
}

template<typename T>
fn inline T cuberoot(const T value)
{
    return exp(log(value) / static_cast<T>(3.0));
}

/*
 *      a ma + b mb
 * x = -------------
 *        ma + mb
 */

template<typename T>
fn inline T mix(const T a, const T ma, const T b, const T mb)
{
    return (a * ma + b * mb) / (ma + mb);
}

/*
 * w = pi fc dt
 *
 *       w
 * a = -----
 *     1 + w
 *
 * v = a (x - s)
 * y = v + s
 * s = y + v
 */

template<typename T, size_t L = 1>
struct lowpass_filter_s
{
    static constexpr T pi = g_pi_r;
    static constexpr T dt = g_dt_s;
    std::array<T, L> state = {};
    std::array<T, L> alpha = {};

    fn void set_cutoff_frequency(const T cutoff_freq_hz, const size_t i = 0)
    {
        const T w = pi * dt * cutoff_freq_hz;
        alpha[i] = w / (1 + w);
    }

    fn T filter(const T x, const size_t i = 0)
    {
        const T v = alpha[i] * (x - state[i]);
        const T y = v + state[i];
        state[i] = y + v;
        return y;
    }
};

/*
 * w = pi fc dt
 *
 *       w
 * a = -----
 *     1 + w
 *
 * v = a (x - s)
 * y = x - (v + s)
 * s = s + 2 v
 */

template<typename T, size_t L = 1>
struct highpass_filter_s
{
    static constexpr T pi = g_pi_r;
    static constexpr T dt = g_dt_s;
    std::array<T, L> state = {};
    std::array<T, L> alpha = {};

    fn void set_cutoff_frequency(const T cutoff_freq_hz, const size_t i = 0)
    {
        const T w = pi * dt * cutoff_freq_hz;
        alpha[i] = w / (1 + w);
    }

    fn T filter(const T x, const size_t i = 0)
    {
        const T v = alpha[i] * (x - state[i]);
        const T y = x - (v + state[i]);
        state[i] += 2 * v;
        return y;
    }
};

/*
 * y = lowpass(highpass(x))
 */

template<typename T, size_t L = 1>
struct bandpass_filter_s
{
    highpass_filter_s<T, L> highpass = {};
    lowpass_filter_s<T, L> lowpass = {};

    fn void set_cutoff_frequency(const T cutoff_freq_hz, const size_t i = 0)
    {
        highpass.set_cutoff_frequency(cutoff_freq_hz, i);
        lowpass.set_cutoff_frequency(cutoff_freq_hz, i);
    }

    fn T filter(const T x, const size_t i = 0)
    {
        return lowpass.filter(highpass.filter(x, i), i);
    }
};

template<size_t H, size_t PY>
requires (H % 2 == 1)
struct flow_s
{
    static constexpr size_t N = H - 1;

    std::array<double, H> chamber_prev_volume_m3 = {};
    std::array<double, H> chamber_volume_m3 = {};
    std::array<double, H> chamber_nozzle_flow_area_m2 = {};
    std::array<double, H> chamber_nozzle_real_flow_area_m2 = {};
    std::array<double, H> chamber_nozzle_open_ratio = {};
    std::array<double, H> chamber_static_pressure_pa = {};
    std::array<double, H> chamber_dynamic_pressure_pa = {};
    std::array<double, H> chamber_total_pressure_pa = {};
    std::array<double, H> chamber_static_temperature_k = {};
    std::array<double, H> chamber_dynamic_temperature_k = {};
    std::array<double, H> chamber_total_temperature_k = {};
    std::array<double, H> chamber_mass_kg = {};
    std::array<double, H> chamber_air_ratio = {};
    std::array<double, H> chamber_fuel_ratio = {};
    std::array<double, H> chamber_air_fuel_ratio = {};
    std::array<double, H> chamber_bulk_momentum_kg_m_per_s = {};
    std::array<double, H> nozzle_mach = {};
    std::array<double, H> nozzle_direction = {};
    std::array<double, H> nozzle_velocity_m_per_s = {};
    std::array<double, H> nozzle_static_density_kg_per_m3 = {};
    std::array<double, H> nozzle_static_temperature_k = {};
    std::array<double, H> nozzle_mass_flow_rate_kg_per_s = {};
    std::array<double, H> nozzle_turbulence_m_per_s = {};
    std::array<double, H> parcel_mass_kg = {};
    std::array<double, H> parcel_static_temperature_k = {};
    std::array<uint32_t, H> nozzle_noise_seed = {};
    std::array<double, H> nozzle_noise = {};
    std::array<double, H> nozzle_turbulence_cutoff_hz = {};
    bandpass_filter_s<double, H> nozzle_turbulence_bandpass = {};
    std::array<bool, H> panic = {};
    double piston_injector_enabled = 0.0;
    double piston_chamber_flame_height_m = 0.0;
    double piston_chamber_mass_burned_kg = 0.0;
    double piston_chamber_radius_m = 0.0;
    bool piston_chamber_on_fire = false;
    double turbulence_ratio = 0.0;

    /*
     *     Ps * V
     * m = -------
     *     Rs * Ts
     */

    fn void calc_chamber_ambients()
    {
        for(size_t i = 0; i < H; i++)
        {
            chamber_static_temperature_k[i] = g_ambient_temperature_k;
            chamber_static_pressure_pa[i] = g_ambient_pressure_pa;
            chamber_air_ratio[i] = 1.0;
            chamber_fuel_ratio[i] = 0.0;
        }
        for(size_t i = 0; i < H; i++)
        {
            const double Ps = chamber_static_pressure_pa[i];
            const double V = chamber_volume_m3[i];
            const double Rs = g_specific_gas_constant_j_per_kg_k;
            const double Ts = chamber_static_temperature_k[i];
            chamber_mass_kg[i] = (Ps * V) / (Rs * Ts);
        }
    }

    /*
     *       m * Rs * T
     * Ps = ------------
     *           V
     */

    fn void calc_chamber_static_pressures()
    {
        for(size_t i = 0; i < N; i++)
        {
            const double m = chamber_mass_kg[i];
            const double Rs = g_specific_gas_constant_j_per_kg_k;
            const double Ts = chamber_static_temperature_k[i];
            const double V = chamber_volume_m3[i];
            chamber_static_pressure_pa[i] = m * Rs * Ts / V;
        }
    }

    /*              ____________________
     *             /
     *            /            y - 1
     *           /             -----
     *          /                y
     *         /   2         Pt
     * M = _  /  ----- * [ (----) - 1 ]
     *      \/   y - 1       Ps
     */

    fn void calc_nozzle_machs()
    {
        for(size_t i = 0; i < N; i++)
        {
            const size_t j = i + 1;
            const double X = (2.0 / (g_gamma - 1.0));
            const double Pi = chamber_total_pressure_pa[i];
            const double Pj = chamber_total_pressure_pa[j];
            const double Pt = fmax(Pi, Pj);
            const double Ps = fmin(Pi, Pj);
            const double direction = Pi > Pj ? 1.0 : -1.0;

            /*
             *      y - 1                        3
             *      ----- = 0.3333... where y = ---
             *        y                          2
             * Term
             */

            static_assert(g_gamma == 1.5);
            const double Y = cuberoot(Pt / Ps);
            const double M = direction * sqrt(X * (Y - 1.0));
            const double A = chamber_nozzle_real_flow_area_m2[i];
            const double mute = A == 0.0 ? 0.0 : 1.0;

            /*
             * Mach integration fix.
             *
             *  dM            1      1
             * ---- = -c A ( ---- + ---- )
             *  dt            Vi     Vj
             *
             *                1      1
             * dM = c A dt ( ---- + ---- )
             *                Vi     Vj
             *
             *         | M - dM / 2    M > dM
             * Mavg =  |
             *         | M^2 / (2 dM)  otherwise
             */

            const double Ti = chamber_total_temperature_k[i];
            const double Tj = chamber_total_temperature_k[j];
            const double Tt = Pi > Pj ? Ti : Tj;
            const double Vi = chamber_volume_m3[i];
            const double Vj = chamber_volume_m3[j];
            const double c = sqrt(g_gamma * g_specific_gas_constant_j_per_kg_k * Tt);
            const double dM = fmax(c * g_dt_s * A * (1.0 / Vi + 1.0 / Vj), 1e-12);
            const double Ma = fabs(M);
            const double Mr0 = Ma - 0.5 * dM;
            const double Mr1 = 0.5 * Ma * Ma / dM;
            const double Mr = Ma > dM ? Mr0 : Mr1;
            const double Mm = mute * direction * Mr;
            const double Mc = clamper(Mm, -1.0, 1.0);
            nozzle_mach[i] = Mc;
            nozzle_direction[i] = direction;
        }
    }

    /*
     *
     * Pt = Ps + Pd
     *
     */

    fn void calc_chamber_total_pressures()
    {
        for(size_t i = 0; i < H; i++)
        {
            const double Ps = chamber_static_pressure_pa[i];
            const double Pd = chamber_dynamic_pressure_pa[i];
            chamber_total_pressure_pa[i] = Ps + Pd;
        }
    }

    /*
     *
     * Tt = Ts + Td
     *
     */

    fn void calc_chamber_total_temperatures()
    {
        for(size_t i = 0; i < H; i++)
        {
            const double Ts = chamber_static_temperature_k[i];
            const double Td = chamber_dynamic_temperature_k[i];
            chamber_total_temperature_k[i] = Ts + Td;
        }
    }

    /*
     *               ______________
     *              /
     *             /  y * Pt / pt
     *            /  -------------
     *           /       y - 1  2
     * u = M _  /    1 + ----- M
     *        \/           2
     *
     *        Pt
     * pt = -------
     *      Rs * Tt
     *
     */

    fn void calc_nozzle_velocities()
    {
        for(size_t i = 0; i < N; i++)
        {
            const size_t j = i + 1;
            const double Rs = g_specific_gas_constant_j_per_kg_k;
            const double M = nozzle_mach[i];
            const double d = nozzle_direction[i];
            const double Tt = d > 0.0 ? chamber_total_temperature_k[i] : chamber_total_temperature_k[j];
            const double X = g_gamma * Rs * Tt;
            const double Y = 0.5 * (g_gamma - 1.0) * M * M;
            const double u = M * sqrt(X / (1.0 + Y));
            nozzle_velocity_m_per_s[i] = u;
        }
    }

    /*
     *              pt
     * ps = -------------------
     *                      1
     *                    -----
     *                    y - 1
     *           y - 1  2
     *      (1 + ----- M )
     *             2
     */

    fn void calc_nozzle_static_densities()
    {
        for(size_t i = 0; i < N; i++)
        {
            const size_t j = i + 1;
            const double Rs = g_specific_gas_constant_j_per_kg_k;
            const double M = nozzle_mach[i];
            const double d = nozzle_direction[i];
            const double Pt = d > 0.0 ? chamber_total_pressure_pa[i] : chamber_total_pressure_pa[j];
            const double Tt = d > 0.0 ? chamber_total_temperature_k[i] : chamber_total_temperature_k[j];
            const double pt = Pt / (Rs * Tt);

            /*
             *        1                  3
             *      ----- = 2 where y = ---
             *      y - 1                2
             * Term
             */

            static_assert(g_gamma == 1.5);
            const double C = 1.0 + 0.5 * (g_gamma - 1.0) * M * M;
            nozzle_static_density_kg_per_m3[i] = pt / (C * C);
        }
    }

    /*
     *
     *              Tt
     * Ts = ------------------
     *            (y - 1)  2
     *        1 + ------- M
     *               2
     */

    fn void calc_nozzle_static_temperatures()
    {
        for(size_t i = 0; i < N; i++)
        {
            const size_t j = i + 1;
            const double M = nozzle_mach[i];
            const double d = nozzle_direction[i];
            const double Tt = d > 0.0 ? chamber_total_temperature_k[i] : chamber_total_temperature_k[j];
            const double Tns = Tt / (1.0 + 0.5 * (g_gamma - 1.0) * M * M);
            nozzle_static_temperature_k[i] = Tns;
        }
    }

    fn void seed_nozzle_noises(const uint32_t seed)
    {
        for(size_t i = 0; i < H; i++)
        {
            nozzle_noise_seed[i] = 0x9E3779B9u * (seed * H + i + 1);
        }
    }

    /*
     * s = s ^ (s << 13)
     * s = s ^ (s >> 17)
     * s = s ^ (s << 5)
     */

    fn void calc_nozzle_noise_seeds()
    {
        for(size_t i = 0; i < N; i++)
        {
            uint32_t s = nozzle_noise_seed[i];
            s ^= s << 13;
            s ^= s >> 17;
            s ^= s << 5;
            nozzle_noise_seed[i] = s;
        }
    }

    /*
     *           ___    s
     * noise = \/ 3  -------
     *                s_max
     */

    fn void calc_nozzle_noises()
    {
        for(size_t i = 0; i < N; i++)
        {
            const int32_t s = nozzle_noise_seed[i];
            nozzle_noise[i] = sqrt(3.0) * s / std::numeric_limits<int32_t>::max();
        }
    }

    /*
     *           |u|
     * fc = St  -----     St = 0.2
     *           Dh
     *
     *            _____
     *           / 4 A
     * Dh =  _  / -----
     *        \/   pi
     */

    fn void calc_nozzle_turbulence_cutoff_frequencies()
    {
        for(size_t i = 0; i < N; i++)
        {
            const double u = nozzle_velocity_m_per_s[i];
            const double A = chamber_nozzle_real_flow_area_m2[i];
            const double Dh = fmax(sqrt(4.0 * A / g_pi_r), 1e-6);
            nozzle_turbulence_cutoff_hz[i] = fmax(0.2 * fabs(u) / Dh, 1.0);
        }
    }

    /*
     *               3
     * u' = ratio |M|  u k bandpass(noise)
     *
     *            ___________
     *           /     2
     * k =  _  /  ---------
     *       \/   a (1 - a)
     */

    fn void calc_nozzle_turbulences()
    {
        auto& bp = nozzle_turbulence_bandpass;
        for(size_t i = 0; i < N; i++)
        {
            const double fc = nozzle_turbulence_cutoff_hz[i];
            bp.set_cutoff_frequency(fc, i);
            const double a = bp.lowpass.alpha[i];
            const double k = sqrt(2.0 / (a * (1.0 - a)));
            const double y = bp.filter(nozzle_noise[i], i);
            const double M = fabs(nozzle_mach[i]);
            const double u = nozzle_velocity_m_per_s[i];
            nozzle_turbulence_m_per_s[i] = turbulence_ratio * M * M * M * u * k * y;
        }
    }

    fn void calc_nozzle_real_flow_areas()
    {
        for(size_t i = 0; i < N; i++)
        {
            const double r = chamber_nozzle_open_ratio[i];
            const double A = chamber_nozzle_flow_area_m2[i];
            chamber_nozzle_real_flow_area_m2[i] = r * A;
        }
    }

    /* .
     * m = ps A u
     *
     */

    fn void calc_nozzle_mass_flow_rates()
    {
        for(size_t i = 0; i < N; i++)
        {
            const double ps = nozzle_static_density_kg_per_m3[i];
            const double A = chamber_nozzle_real_flow_area_m2[i];
            const double u = nozzle_velocity_m_per_s[i];
            const double mdot = ps * A * u;
            nozzle_mass_flow_rate_kg_per_s[i] = mdot;
        }
    }

    /*
     *      .
     * mp = m dt
     * Tsp = Ts,upstream
     *
     */

    fn void calc_nozzle_parcels()
    {
        for(size_t i = 0; i < N; i++)
        {
            const size_t j = i + 1;
            const double mdot = nozzle_mass_flow_rate_kg_per_s[i];
            const double dm = mdot * g_dt_s;
            parcel_mass_kg[i] = dm;
            const double Tsi = chamber_static_temperature_k[i];
            const double Tsj = chamber_static_temperature_k[j];
            const double Tsp = mdot > 0.0 ? Tsi : Tsj;
            parcel_static_temperature_k[i] = Tsp;
        }
    }

    /*                  y - 1
     *               V1
     * Ts2 = Ts1 * (----)
     *               V2
     */

    fn void calc_compressions()
    {
        for(size_t i = 0; i < N; i++)
        {
            const double Ts1 = chamber_static_temperature_k[i];
            const double V1 = chamber_prev_volume_m3[i];
            const double V2 = chamber_volume_m3[i];
            const double dv = V1 / V2;

            /*
             *               1             3
             *      y - 1 = --- where y = ---
             * Term          2             2
             *
             */

            static_assert(g_gamma == 1.5);
            chamber_static_temperature_k[i] = Ts1 * sqrt(dv);
        }
    }

    /*
     *      Cv Ts m + Cp Tp dm     Ts m + y Tp dm
     * Ts = ------------------- = ----------------
     *        Cv (m + dm)              m + dm
     *
     */

    fn void calc_energy_transfers()
    {
        for(size_t i = 0; i < N; i++)
        {
            const size_t j = i + 1;
            const double dm = parcel_mass_kg[i];
            const double Tsp = parcel_static_temperature_k[i];
            const double Tsi = chamber_static_temperature_k[i];
            const double Tsj = chamber_static_temperature_k[j];
            const double mi = chamber_mass_kg[i];
            const double mj = chamber_mass_kg[j];
            const double Hp = g_gamma * Tsp;
            chamber_static_temperature_k[i] = dm < 0.0 ? mix(Tsi, mi, Hp, -dm) : Tsi;
            chamber_static_temperature_k[j] = dm > 0.0 ? mix(Tsj, mj, Hp, dm) : Tsj;
        }
    }

    /*
     *                  y - 1
     *               m1
     * Ts2 = Ts1 * (----)
     *               m2
     *
     */

    fn void calc_mass_transfers()
    {
        for(size_t i = 0; i < N; i++)
        {
            const size_t j = i + 1;
            const double mi = chamber_mass_kg[i];
            const double mj = chamber_mass_kg[j];
            const double dm = parcel_mass_kg[i];
            const double m0 = mi - dm;
            const double m1 = mj + dm;

            /*
             *               1             3
             *      y - 1 = --- where y = ---
             * Term          2             2
             *
             */

            const double ap = dm > 0.0 ? chamber_air_ratio[i] : chamber_air_ratio[j];
            const double fp = dm > 0.0 ? chamber_fuel_ratio[i] : chamber_fuel_ratio[j];
            chamber_air_ratio[i] = mix(chamber_air_ratio[i], mi, ap, -dm);
            chamber_air_ratio[j] = mix(chamber_air_ratio[j], mj, ap, dm);
            chamber_fuel_ratio[i] = mix(chamber_fuel_ratio[i], mi, fp, -dm);
            chamber_fuel_ratio[j] = mix(chamber_fuel_ratio[j], mj, fp, dm);
            static_assert(g_gamma == 1.5);
            chamber_static_temperature_k[i] *= dm > 0.0 ? sqrt(m0 / mi) : 1.0;
            chamber_static_temperature_k[j] *= dm < 0.0 ? sqrt(m1 / mj) : 1.0;
            chamber_mass_kg[i] = m0;
            chamber_mass_kg[j] = m1;
        }

        for(size_t i = 0; i < N; i++)
        {
            const size_t j = i + 1;
            const double dm = parcel_mass_kg[i];
            const double u = nozzle_velocity_m_per_s[i];
            const double p = dm * u;
            chamber_bulk_momentum_kg_m_per_s[i] -= p;
            chamber_bulk_momentum_kg_m_per_s[j] += p;
        }

        /*               ___________
         *              /
         * pmax = m _  / y * Rs * Ts
         *           \/
         */

        for(size_t i = 0; i < N; i++)
        {
            const double Rs = g_specific_gas_constant_j_per_kg_k;
            const double Ts = chamber_static_temperature_k[i];
            const double m = chamber_mass_kg[i];
            const double p = chamber_bulk_momentum_kg_m_per_s[i];
            const double pmax = m * sqrt(g_gamma * Rs * Ts);
            chamber_bulk_momentum_kg_m_per_s[i] = clamper(p, -pmax, pmax);
        }
    }

    /*
     *      1     2
     * q = --- p u
     *      2
     */

    fn void calc_chamber_dynamic_pressures()
    {
        for(size_t i = 0; i < N; i++)
        {
            const double u = chamber_bulk_momentum_kg_m_per_s[i] / chamber_mass_kg[i];
            const double p = chamber_mass_kg[i] / chamber_volume_m3[i];
            const double q = 0.5 * p * u * u;
            chamber_dynamic_pressure_pa[i] = q;
        }
    }

    /*         2
     *        u
     * Td = ------
     *       2 Cp
     */

    fn void calc_chamber_dynamic_temperatures()
    {
        for(size_t i = 0; i < N; i++)
        {
            const double u = chamber_bulk_momentum_kg_m_per_s[i] / chamber_mass_kg[i];
            const double Cv = g_cv_j_per_kg_k;
            const double Cp = g_gamma * Cv;
            const double Td = 0.5 * u * u / Cp;
            chamber_dynamic_temperature_k[i] = Td;
        }
    }

    /*
     *               Xa
     * mf = max(dm (-----  - Xf), 0)
     *               AFR
     */

    fn void calc_port_injection()
    {
        const size_t i = PY - 2;
        const size_t j = PY - 1;
        const double dm = fmax(parcel_mass_kg[i], 0.0);
        const double Xa = chamber_air_ratio[i];
        const double Xf = chamber_fuel_ratio[i];
        const double mf = piston_injector_enabled * fmax(dm * (Xa / g_stoich_air_fuel_ratio - Xf), 0.0);
        const double M = chamber_mass_kg[j];
        chamber_air_ratio[j] = mix(chamber_air_ratio[j], M, 0.0, mf);
        chamber_fuel_ratio[j] = mix(chamber_fuel_ratio[j], M, 1.0, mf);
        chamber_mass_kg[j] = M + mf;
    }

    fn void ignite_piston_chamber()
    {
        piston_chamber_flame_height_m = 0.0;
        piston_chamber_mass_burned_kg = 0.0;
        piston_chamber_on_fire = true;
    }

    fn void calc_combustion()
    {
        if(piston_chamber_on_fire)
        {
            if(not piston_injector_enabled)
            {
                piston_chamber_on_fire = false;
                return;
            }
            const double M = chamber_mass_kg[PY];
            const double V = chamber_volume_m3[PY];

            /*
             *              Ts    2
             *           [------]
             *             Ts0
             * S =  0.4 ----------------
             *              Ps    0.125
             *           [------]
             *             Ps0
             */

            const double Ts = chamber_static_temperature_k[PY];
            const double Ts0 = g_ambient_temperature_k;
            const double Ps = chamber_static_pressure_pa[PY];
            const double Ps0 = g_ambient_pressure_pa;
            const double Tr = Ts / Ts0;
            const double Pr = Ps/ Ps0;
            const double S = 0.4 * Tr * Tr / sqrt(sqrt(sqrt(Pr)));

            /*
             *                 2
             * Vb = dh * pi * r
             *
             */

            const double dh = S * g_dt_s;
            const double h1 = piston_chamber_flame_height_m;
            const double h2 = h1 + dh;
            const double r = piston_chamber_radius_m;
            const double Vb = (h2 - h1) * g_pi_r * r * r;

            /*
             *      M
             * p = ---
             *      V
             *
             * Mburned = Vb * p
             *
             */

            const double p = M / V;
            const double Mb = Vb * p;

            /*
             *              Mb                                Ma
             * k = ----------------------   mf = k * min(Mf, -----)   Q = mf * LHV
             *      max(M - Mburned, Mb)                      AFR
             *
             *             Q
             * Ts = Ts + ------
             *            M Cv
             *
             */

            const double TMb = piston_chamber_mass_burned_kg + Mb;
            const double k = Mb / fmax(M - piston_chamber_mass_burned_kg, Mb);
            const double Ma = M * chamber_air_ratio[PY];
            const double Mf = M * chamber_fuel_ratio[PY];
            const double MFb = k * fmin(Mf, Ma / g_stoich_air_fuel_ratio);
            chamber_air_ratio[PY] -= MFb * g_stoich_air_fuel_ratio / M;
            chamber_fuel_ratio[PY] -= MFb / M;
            const double Q = MFb * g_energy_octane_j_per_kg;
            const double Cv = g_cv_j_per_kg_k;
            const double dTs = Q / (M * Cv);
            chamber_static_temperature_k[PY] += dTs;
            piston_chamber_on_fire = TMb < M;
            piston_chamber_flame_height_m = h2;
            piston_chamber_mass_burned_kg = TMb;
        }
    }

    /*
     *       Xa
     * AFR = --
     *       Xf
     */

    fn void calc_air_fuel_ratio()
    {
        for(size_t i = 0; i < H; i++)
        {
            const double Xa = chamber_air_ratio[i];
            const double Xf = chamber_fuel_ratio[i];
            chamber_air_fuel_ratio[i] = fmin(Xa / fmax(Xf, 1e-9), 50.0);
        }
    }

    fn void calc_panics()
    {
        for(size_t i = 0; i < N; i++)
        {
            panic[i] |= chamber_mass_kg[i] <= 0.0;
            panic[i] |= chamber_static_temperature_k[i] <= 0.0;
            panic[i] |= chamber_static_pressure_pa[i] <= 0.0;
        }
    }

    fn void update()
    {
        calc_chamber_dynamic_pressures();
        calc_chamber_dynamic_temperatures();
        calc_chamber_static_pressures();
        calc_chamber_total_pressures();
        calc_chamber_total_temperatures();
        calc_nozzle_real_flow_areas();
        calc_nozzle_machs();
        calc_nozzle_velocities();
        calc_nozzle_static_densities();
        calc_nozzle_mass_flow_rates();
        calc_nozzle_static_temperatures();
        calc_nozzle_noise_seeds();
        calc_nozzle_noises();
        calc_nozzle_turbulence_cutoff_frequencies();
        calc_nozzle_turbulences();
        calc_nozzle_parcels();
        calc_compressions();
        calc_energy_transfers();
        calc_mass_transfers();
        calc_port_injection();
        calc_combustion();
        calc_air_fuel_ratio();
        calc_panics();
    }
};

template<size_t W>
struct sparkplugs_s
{
    static constexpr double fire_delay_theta_r = 1e-1;
    std::array<double, W> engage_theta_r = {};
    std::array<bool, W> prev_fired = {};
    std::array<bool, W> fired = {};
    std::array<bool, W> rising_edge = {};
    double flywheel_theta_r = 0.0;

    fn void calc_fired()
    {
        for(size_t i = 0; i < W; i++)
        {
            prev_fired[i] = fired[i];
            const double theta0_r = modulos(flywheel_theta_r, g_otto_cycle_r);
            const double theta1_r = engage_theta_r[i] >= g_otto_cycle_r ? (engage_theta_r[i] - g_otto_cycle_r) : engage_theta_r[i];
            fired[i] = theta0_r > theta1_r + fire_delay_theta_r;
        }
    }

    fn void calc_rising_edge()
    {
        for(size_t i = 0; i < W; i++)
        {
            rising_edge[i] = fired[i] and not prev_fired[i];
        }
    }

    fn void update()
    {
        calc_fired();
        calc_rising_edge();
    }
};

template<size_t W>
struct cams_s
{
    std::array<double, W> engage_theta_r = {};
    std::array<double, W> ramp_theta_r = {};
    std::array<double, W> open_ratio = {};
    double flywheel_theta_r = 0.0;
    double flywheel_angular_velocity_r_per_s = 0.0;

    /*      4            1      2      3
     * r = t  [ 35 - 84 t + 70 t - 20 t ]
     *
     */

    fn void calc_open_ratios()
    {
        for(size_t i = 0; i < W; i++)
        {
            double theta0_r = modulos(engage_theta_r[i], g_otto_cycle_r);
            if(theta0_r < 0.0)
            {
                theta0_r += g_otto_cycle_r;
            }
            double theta1_r = modulos(flywheel_theta_r, g_otto_cycle_r);
            if(theta1_r < theta0_r)
            {
                theta1_r += g_otto_cycle_r;
            }
            const double open_r = theta1_r - theta0_r;
            const double t = open_r / ramp_theta_r[i];
            const double a = t * t * t * t;
            const double b = t * a;
            const double c = t * b;
            const double d = t * c;
            const double A = 35.0 * a;
            const double B = 84.0 * b;
            const double C = 70.0 * c;
            const double D = 20.0 * d;
            const double O = A - B + C - D;
            const double R = clamper(O, 0.0, 1.0);
            open_ratio[i] = theta1_r < theta0_r ? 0.0 : R;
        }
    }

    void update()
    {
        calc_open_ratios();
    }
};

template<size_t W>
struct vtec_cams_s: cams_s<W>
{
    double engage_angular_velocity_r_per_s = 0.0;
    double ramp_boost_ratio = 0.0;
    double gain_boost_ratio = 0.0;

    auto boost_ramp()
    {
        const double w0 = engage_angular_velocity_r_per_s;
        const double w1 = this->flywheel_angular_velocity_r_per_s;
        const auto backup = this->ramp_theta_r;
        for(auto& x : this->ramp_theta_r)
        {
            if(w1 > w0)
            {
                x *= ramp_boost_ratio;
            }
        }
        return backup;
    }

    void boost_gain()
    {
        const double w0 = engage_angular_velocity_r_per_s;
        const double w1 = this->flywheel_angular_velocity_r_per_s;
        for(auto& x : this->open_ratio)
        {
            if(w1 > w0)
            {
                x *= gain_boost_ratio;
                x = clamper(x, 0.0, 1.0);
            }
        }
    }

    void just_kicked_in_yo()
    {
        const auto backup = boost_ramp();
        cams_s<W>::calc_open_ratios();
        boost_gain();
        this->ramp_theta_r = backup;
    }

    void update()
    {
        just_kicked_in_yo();
    }
};

template<size_t N>
struct lerp_table_s
{
    std::array<double, N> table = {};

    double at(const double ratio) const
    {
        if(ratio < 0.0)
        {
            return table[0];
        }
        if(ratio >= 1.0)
        {
            return table[N - 1];
        }
        const double x = ratio * (N - 1);
        const size_t i = x;
        const double t = x - i;
        return table[i] + (table[i + 1] - table[i]) * t;
    }
};

/*
 *               1
 * fc = ----------------
 *       2 pi ramp_time
 *
 * open = lowpass(target)
 */

template<size_t N>
struct throttle_s
{
    lerp_table_s<N> mapping = {};
    lowpass_filter_s<double> ramp = {};
    double ramp_time_s = 0.0;
    double target_ratio = 0.0;
    double open_ratio = 0.0;

    fn void update()
    {
        ramp.set_cutoff_frequency(1.0 / (2.0 * g_pi_r * ramp_time_s));
        open_ratio = ramp.filter(target_ratio);
    }
};

struct limiter_s
{
    double max_angular_velocity_r_per_s = 0.0;
    double flywheel_angular_velocity_r_per_s = 0.0;
    double limit_time_s = 0.1;
    size_t cycles = 0;
    bool limiting = false;

    void update()
    {
        const double w0 = max_angular_velocity_r_per_s;
        const double w1 = flywheel_angular_velocity_r_per_s;
        if(not limiting)
        {
            if(w1 > w0)
            {
                limiting = true;
                cycles = 0;
            }
        }
        if(limiting)
        {
            const double time_s = g_dt_s * cycles;
            if(time_s > limit_time_s and w1 < w0)
            {
                limiting = false;
            }
            cycles++;
        }
    }
};

struct injector_s
{
    bool enabled = true;
};

struct disk_s
{
    double angular_velocity_r_per_s = 0.0;
    double mass_kg = 0.0;
    double radius_m = 0.0;
    double moment_of_inertia_kg_m2 = 0.0;
    double theta_r = 0.0;

    /*
     * dw = a * dt
     *
     */

    fn void accelerate(const double angular_acceleration_r_per_s_s)
    {
        const double a = angular_acceleration_r_per_s_s;
        angular_velocity_r_per_s += a * g_dt_s;
        angular_velocity_r_per_s = fmax(angular_velocity_r_per_s, 0.0);
        theta_r += angular_velocity_r_per_s * g_dt_s;
    }

    fn void calc_moment_of_inertia()
    {
        moment_of_inertia_kg_m2 = 0.5 * mass_kg * radius_m * radius_m;
    }
};

struct load_s: disk_s
{
    double rod_friction_n_m_s_per_r = 0.0;
    double brake_friction_n_m_s_per_r = 0.0;
    double friction_torque_n_m = 0.0;
    double total_torque_n_m = 0.0;
    double max_angular_velocity_r_per_s = 0.0;
    bool brake_engaged = false;

    /*
     * Tf = -K w
     *
     */

    fn void calc_friction_torque()
    {
        const double K1 = rod_friction_n_m_s_per_r;
        const double K2 = brake_engaged ? brake_friction_n_m_s_per_r : 0.0;
        const double w = angular_velocity_r_per_s;
        friction_torque_n_m = -w * (K1 + K2);
    }

    fn void calc_total_torque()
    {
        total_torque_n_m = friction_torque_n_m;
    }

    fn void update()
    {
        calc_moment_of_inertia();
        calc_friction_torque();
        calc_total_torque();
    }
};

struct crankshaft_s: disk_s
{
    fn void update()
    {
        calc_moment_of_inertia();
    }
};

struct flywheel_s: disk_s
{
    double theta_r = 0.0;
    double last_theta_r = 0.0;

    /*
     * dth = w * dt
     *
     */

    fn void turn()
    {
        last_theta_r = theta_r;
        const double w = angular_velocity_r_per_s;
        theta_r += w * g_dt_s;
    }

    fn bool otto_cycled()
    {
        const double t0 = modulos(last_theta_r, g_otto_cycle_r);
        const double t1 = modulos(theta_r, g_otto_cycle_r);
        return t0 > t1;
    }

    fn void update()
    {
        calc_moment_of_inertia();
    }
};

/*
 * Spring damper clutch, slips above Tmax.
 *
 *            1
 * I = ---------------
 *       1       N^2
 *      ----  +  ----
 *       Il       Ir
 *
 *                     2
 * w = 2 pi f   K = I w    C = 2 z I w
 *
 * phi = phi + (wl - wr) dt
 *
 * T = clamp(K phi + C (wl - wr), -Tmax, Tmax)
 */

struct clutch_s
{
    double frequency_hz = 0.0;
    double damping_ratio = 0.0;
    double capacity_n_m = 0.0;
    double twist_r = 0.0;
    bool engaged = false;

    fn double calc_torque(
        const double angular_velocity_flywheel_r_per_s,
        const double angular_velocity_transmission_r_per_s,
        const double moment_of_inertia_kg_m2)
    {
        if(not engaged)
        {
            twist_r = 0.0;
            return 0.0;
        }
        const double wl = angular_velocity_flywheel_r_per_s;
        const double wr = angular_velocity_transmission_r_per_s;
        const double I = moment_of_inertia_kg_m2;
        const double w = 2.0 * g_pi_r * frequency_hz;
        const double K = I * w * w;
        const double C = 2.0 * damping_ratio * I * w;
        const double Tmax = capacity_n_m;
        twist_r += (wl - wr) * g_dt_s;
        twist_r = clamper(twist_r, -Tmax / K, Tmax / K);
        return clamper(K * twist_r + C * (wl - wr), -Tmax, Tmax);
    }
};

template<size_t N>
struct gearbox_s
{
    static constexpr size_t last_gear = N - 1;
    std::array<double, N> ratios = {};
    size_t gear = 0;

    double lookup_gear_ratio()
    {
        return ratios[gear];
    }
};

/* ------- + block_deck_surface_m
 *         | head_clearance_height_m
 * ------- +
 * |     | | head_compression_height_m
 * |  o  | + pin_x_m, pin_y_m
 * |     | |
 * |-----| |
 *   | |   |
 *   | |   | connecting_rod_length_m
 *   | |   |
 *   | |   |
 *   | |   |
 *   |o|   + bearing_x_m, bearing_y_m
 *    |    |
 *    |    | crank_throw_length_m
 *    |    |
 *    o    + origin
 */

template<size_t W, typename D>
struct pistons_base_s
{
    std::array<double, W> diameter_m = {};
    std::array<double, W> crank_throw_length_m = {};
    std::array<double, W> connecting_rod_length_m = {};
    std::array<double, W> connecting_rod_mass_kg = {};
    std::array<double, W> head_mass_density_kg_per_m3 = {};
    std::array<double, W> head_compression_height_m = {};
    std::array<double, W> head_clearance_height_m = {};
    std::array<double, W> bank_angle_r = {};
    std::array<double, W> theta0_r = {};
    std::array<double, W> theta_r = {};
    std::array<double, W> sint = {};
    std::array<double, W> cost = {};
    std::array<double, W> pin_phi_r = {};
    std::array<double, W> pin_x_m = {};
    std::array<double, W> pin_y_m = {};
    std::array<double, W> pin_dy_m_per_r = {};
    std::array<double, W> pin_ddy_m_per_r2 = {};
    std::array<double, W> bearing_x_m = {};
    std::array<double, W> bearing_y_m = {};
    std::array<double, W> volumes_m3 = {};
    std::array<double, W> head_mass_kg = {};
    std::array<double, W> moment_of_inertia_kg_m2 = {};
    std::array<double, W> gas_torque_n_m = {};
    std::array<double, W> inertia_torque_n_m = {};
    std::array<double, W> friction_torque_n_m = {};
    std::array<double, W> total_torque_n_m = {};
    std::array<double, W> chamber_static_pressure_pa = {};
    std::array<double, W> friction_n_m_s2_per_r2 = {};
    double flywheel_angular_velocity_r_per_s = 0.0;
    double flywheel_theta_r = 0.0;

    /*
     * t = t0 + t1
     */

    fn void calc_thetas()
    {
        for(size_t i = 0; i < W; i++)
        {
            theta_r[i] = flywheel_theta_r - theta0_r[i];
        }
    }

    /*
     *  bore
     *    \  b |   / throw
     *     \   |  /
     *      \  | /  t
     *       \ |/
     *        o
     *
     * s = sin(t - b)
     * c = cos(t - b)
     */

    fn void calc_sin_cos()
    {
        for(size_t i = 0; i < W; i++)
        {
            const double t = theta_r[i] - bank_angle_r[i];
            sint[i] = sin(t);
            cost[i] = cos(t);
        }
    }

    fn void calc_pin_phi()
    {
        for(size_t i = 0; i < W; i++)
        {
            const double r = crank_throw_length_m[i];
            const double l = connecting_rod_length_m[i];
            pin_phi_r[i] = -asin(sint[i] * r / l);
        }
    }

    /*
     *                        ________________
     *                       /
     *                      /  2    2    2
     * y = r * cos(t) + _  /  l  - r  sin (t)
     *                   \/
     */

    fn void calc_positions()
    {
        for(size_t i = 0; i < W; i++)
        {
            const double r = crank_throw_length_m[i];
            const double l = connecting_rod_length_m[i];
            const double x = r * sint[i];
            const double y = r * cost[i];
            bearing_x_m[i] = x;
            bearing_y_m[i] = y;
            pin_x_m[i] = 0.0;
            pin_y_m[i] = y + sqrt(l * l - x * x);
        }
    }

    /*
     *                       ______________
     *      r               /      2    2
     * k = ---     q =  _  /  1 - k  sin (t)
     *      l            \/
     *
     *                       k cos(t)
     * y' = -r sin(t) [ 1 + ---------- ]
     *                          q
     *
     *                             2         2          3    2       2
     *                        k [cos (t) - sin (t)]    k  sin (t) cos (t)
     * y'' = -r [ cos(t)  +  ----------------------- + ------------------ ]
     *                                 q                        3
     *                                                         q
     */

    fn void calc_pin_derivatives()
    {
        for(size_t i = 0; i < W; i++)
        {
            const double r = crank_throw_length_m[i];
            const double l = connecting_rod_length_m[i];
            const double k = r / l;
            const double s = sint[i];
            const double c = cost[i];
            const double q = sqrt(1.0 - k * k * s * s);
            const double X = k * (c * c - s * s) / q;
            const double Y = k * k * k * s * s * c * c / (q * q * q);
            pin_dy_m_per_r[i] = -r * s * (1.0 + k * c / q);
            pin_ddy_m_per_r2[i] = -r * (c + X + Y);
        }
    }

    /*
     *         2
     * v = pi r  h
     *
     */

    fn void calc_volumes()
    {
        for(size_t i = 0; i < W; i++)
        {
            const double r = crank_throw_length_m[i];
            const double l = connecting_rod_length_m[i];
            const double cm = head_compression_height_m[i];
            const double cl = head_clearance_height_m[i];
            const double block_deck_surface_m = r + l + cm + cl;
            const double y = pin_y_m[i] + cm;
            const double radius = diameter_m[i] / 2.0;
            const double h = block_deck_surface_m - y;
            volumes_m3[i] = g_pi_r * radius * radius * h;
        }
    }

    /*           2
     * M = pi * r  * h * p
     *
     */

    fn void calc_masses()
    {
        for(size_t i = 0; i < W; i++)
        {
            const double r = 0.5 * diameter_m[i];
            const double h = 2.0 * head_compression_height_m[i];
            const double p = head_mass_density_kg_per_m3[i];
            head_mass_kg[i] = g_pi_r * r * r * h * p;
        }
    }

    /*
     *          1
     * m = mp + --- mr
     *          3
     *
     */

    double calc_reciprocating_mass_kg(const size_t i) const
    {
        return head_mass_kg[i] + (1.0 / 3.0) * connecting_rod_mass_kg[i];
    }

    /*
     *           2    2      2
     * I = m * y'  + --- mr r
     *                3
     */

    fn void calc_moments_of_inertia()
    {
        for(size_t i = 0; i < W; i++)
        {
            const double r = crank_throw_length_m[i];
            const double m = calc_reciprocating_mass_kg(i);
            const double mr = connecting_rod_mass_kg[i];
            const double dy = pin_dy_m_per_r[i];
            moment_of_inertia_kg_m2[i] = m * dy * dy + (2.0 / 3.0) * mr * r * r;
        }
    }

    /*
     * Tg = -Pg A y'
     *
     */

    fn void calc_gas_torques()
    {
        for(size_t i = 0; i < W; i++)
        {
            const double Pg = chamber_static_pressure_pa[i] - g_ambient_pressure_pa;
            const double ar = diameter_m[i] / 2.0;
            const double A = g_pi_r * ar * ar;
            gas_torque_n_m[i] = -Pg * A * pin_dy_m_per_r[i];
        }
    }

    /*
     *         1   dI   2               2
     * Ti = - --- ---- w  = -m y' y''  w
     *         2   dt
     */

    fn void calc_inertia_torques()
    {
        for(size_t i = 0; i < W; i++)
        {
            const double m = calc_reciprocating_mass_kg(i);
            const double w = flywheel_angular_velocity_r_per_s;
            inertia_torque_n_m[i] = -m * pin_dy_m_per_r[i] * pin_ddy_m_per_r2[i] * w * w;
        }
    }

    /*
     *      W
     *     ____
     *     \
     * T = /___ Ti
     */

    double calc_engine_inertia_torque() const
    {
        double T = 0.0;
        for(size_t i = 0; i < W; i++)
        {
            T += inertia_torque_n_m[i];
        }
        return T;
    }

    /*
     * Tf = -K w | w |
     *
     */

    fn void calc_friction_torque()
    {
        for(size_t i = 0; i < W; i++)
        {
            const double K = friction_n_m_s2_per_r2[i];
            const double w = flywheel_angular_velocity_r_per_s;
            friction_torque_n_m[i] = -K * w * fabs(w);
        }
    }

    /*
     * Tt = Tg + Ti + Tf
     *
     */

    fn void calc_total_torque()
    {
        for(size_t i = 0; i < W; i++)
        {
            const double Tg = gas_torque_n_m[i];
            const double Ti = inertia_torque_n_m[i];
            const double Tf = friction_torque_n_m[i];
            total_torque_n_m[i] = Tg + Ti + Tf;
        }
    }

    fn void calc_volumetrics()
    {
        static_cast<D&>(*this).calc_bank_angles();
        calc_thetas();
        calc_sin_cos();
        calc_pin_phi();
        calc_positions();
        calc_pin_derivatives();
        calc_volumes();
        calc_masses();
        calc_moments_of_inertia();
    }

    fn void update()
    {
        calc_volumetrics();
        calc_gas_torques();
        calc_inertia_torques();
        calc_friction_torque();
        calc_total_torque();
    }
};

/*
 *  |=|
 *   |
 *   |
 *   o
 *
 * b = 0
 */

template<size_t W>
struct inline_pistons_s: pistons_base_s<W, inline_pistons_s<W>>
{
    fn void calc_bank_angles()
    {
        this->bank_angle_r.fill(0.0);
    }
};

/*
 *  0, 2, 4 ...     1, 3, 5 ...
 *
 *       \\    V    //
 *        \\       //
 *          \     /
 *           \   /
 *             o
 *
 *        V
 * b = -+ -   TDC at t0 + b
 *        2
 */

template<size_t W>
requires (W % 2 == 0)
struct v_pistons_s: pistons_base_s<W, v_pistons_s<W>>
{
    double v_angle_r = 0.5 * g_pi_r;

    fn void calc_bank_angles()
    {
        for(size_t i = 0; i < W; i++)
        {
            const double side = i % 2 == 0 ? -1.0 : 1.0;
            this->bank_angle_r[i] = side * 0.5 * v_angle_r;
        }
    }
};

struct piston_connect_s
{
    size_t pipe = 0;
    float connect_m = 0.0f;
    double header_length_m = 0.0;
};

struct packet_s
{
    float velocity_m_per_s = 0.0f;
    float static_density_kg_per_m3 = 0.0f;
    float static_temperature_k = 0.0f;
};

/*
 *      head          head + delay
 *       |                 |
 * +---+---+---+---+---+---+---+---+
 * |   | p |   | p | p |   | p |   |
 * +---+---+---+---+---+---+---+---+
 *       |                 ^
 *      pop               push
 */

template<typename T, size_t N>
requires ((N & (N - 1)) == 0)
struct delay_line_s
{
    static constexpr size_t mask = N - 1;
    std::array<T, N> self = {};
    std::array<bool, N> filled = {};
    size_t head = 0;

    void push(const T& value, const size_t delay)
    {
        const size_t i = (head + min(delay, mask)) & mask;
        self[i] = value;
        filled[i] = true;
    }

    bool pop(T& value)
    {
        const size_t i = head++ & mask;
        const bool popped = filled[i];
        if(popped)
        {
            value = self[i];
            filled[i] = false;
        }
        return popped;
    }
};

template<size_t W, size_t L, size_t S, typename D>
struct pipe_base_s
{
    static constexpr size_t M = L - 1;
    static constexpr size_t header_samples = 4096;
    static constexpr float min_pulse_ratio = 0.25f;
    static constexpr float gamma_f = g_gamma;
    static constexpr float ambient_density_kg_per_m3_f = g_ambient_density_kg_per_m3;
    float length_m = 0.0f;
    float mic_position_m = 0.0f;
    float mic_gain_ratio = 0.0f;
    float outlet_loss_ratio = 0.0f;
    float min_static_pressure_pa = 0.0f;
    float max_static_pressure_pa = 0.0f;

    pipe_base_s()
    {
        reset();
    }

    size_t inlets = 0;
    std::array<float, W> in_connect_m = {};
    std::array<float, W> in_velocity_m_per_s = {};
    std::array<float, W> in_static_density_kg_per_m3 = {};
    std::array<float, W> in_static_temperature_k = {};
    std::array<float, W> in_header_length_m = {};
    std::array<delay_line_s<packet_s, header_samples>, W> headers = {};
    std::array<float, W> out_velocity_m_per_s = {};
    std::array<float, W> out_static_density_kg_per_m3 = {};
    std::array<float, W> out_static_temperature_k = {};

    /*
     * Cells. U is Conserved state: F is flux state: Ff is flux face state.
     *
     * +------+     +------+     +------+       +--------+
     * |  U0  |     |  U1  |     |  U2  | ..... |  UL-1  |
     * +------+     +------+     +------+       +--------+
     * +------+     +------+     +------+       +--------+
     * |  F0  |     |  F1  |     |  F2  | ..... |  FL-1  |
     * +------+     +------+     +------+       +--------+
     *        +-----+      +-----+      +-------+
     *        | Ff0 |      | Ff1 |      | FfM-1 | M = L-1
     *        +-----+      +-----+      +-------+
     *
     * |---------------------- L ------------------------|
     *
     */

    std::array<float, L> U_r = {};
    std::array<float, L> U_ru = {};
    std::array<float, L> U_rEs = {};
    std::array<float, L> F_r = {};
    std::array<float, L> F_ru = {};
    std::array<float, L> F_rEs = {};
    std::array<float, M> Ff_r = {};
    std::array<float, M> Ff_ru = {};
    std::array<float, M> Ff_rEs = {};

    std::array<float, L> speed_of_sound_m_per_s = {};
    std::array<float, L> absolute_speed_of_sound_m_per_s = {};
    std::array<float, L> static_pressure_pa = {};

    /*
     *                1   2    r Rs         1     2
     * rEs = Cv Ts + --- u  = ------- Ts + --- r u
     *                2        y - 1        2
     */

    fn float calc_rEs_from_Ts(const float r, const float u, const float Ts)
    {
        const float ru = r * u;
        const float Rs = g_specific_gas_constant_j_per_kg_k;
        const float rEs = r * Rs * Ts / (gamma_f - 1.0f) + ru * ru / (2.0f * r);
        return rEs;
    }

    /*
     *                     2
     *         Ps       r u
     * rEs = ------- + -----
     *        y - 1      2
     */

    fn float calc_rEs_from_Ps(const float r, const float u, const float Ps)
    {
        const float rEs = Ps / (gamma_f - 1.0f) + 0.5f * r * u * u;
        return rEs;
    }

    /*
     *                            1     2
     * Ps = (y - 1) * r * [ Es - --- * u ]
     *                            2
     */

    fn float calc_Ps_from_Es(const float r, const float u, const float Es)
    {
        const float Ps = (gamma_f - 1.0f) * r * (Es - 0.5f * u * u);
        return Ps;
    }

    fn void to_ambient(const size_t i)
    {
        const float r = g_ambient_density_kg_per_m3;
        const float u = 0.0f;
        const float Ts = g_ambient_temperature_k;
        U_r[i] = r;
        U_ru[i] = r * u;
        U_rEs[i] = calc_rEs_from_Ts(r, u, Ts);
    }

    fn void reset()
    {
        for(size_t i = 0; i < L; i++)
        {
            to_ambient(i);
        }
        out_static_density_kg_per_m3.fill(g_ambient_density_kg_per_m3);
        out_static_temperature_k.fill(g_ambient_temperature_k);
    }

    /*
     * Reflects
     * Velocity
     * +-----+ +---+
     * |     | |   |
     * |  0  | | 1 | ...
     * | -u  | | u |
     * +-----+ +---+
     */

    /*
     *                  x
     * i = 1 + (L - 2) ---    1 <= i <= L - 2
     *                  l
     */

    fn size_t calc_cell(const float position_m)
    {
        const size_t i = 1 + position_m / length_m * (L - 2);
        return min(i, L - 2);
    }

    fn void calc_pipe_closed_left()
    {
        U_r[0] = U_r[1];
        U_ru[0] = -U_ru[1];
        U_rEs[0] = U_rEs[1];
    }

    /*
     *                     Ghost
     * +---+     +-----+ +-----+
     * |   |     |     | |     |
     * | 0 | ... | L-2 | | L-1 |
     * |   |     |  Y  | |  Z  |
     * +---+     +-----+ +-----+
     *
     * w+ = Py - P0 + r c u
     *
     * w- = (b - 1) w+
     *
     *           w+ + w-          w+ - w-
     * Pz = P0 + -------    uz = ---------
     *              2              2 r c
     */

    fn void calc_pipe_open_right()
    {
        const size_t Y = L - 2;
        const size_t Z = L - 1;
        const float P0 = g_ambient_pressure_pa;
        const float ry = U_r[Y];
        const float uy = U_ru[Y] / ry;
        const float Py = calc_static_pressure(Y);
        const float rc = sqrt(gamma_f * Py * ry);
        const float wp = Py - P0 + rc * uy;
        const float wm = (outlet_loss_ratio - 1.0f) * wp;
        const float Ps = P0 + 0.5f * (wp + wm);
        const float u = 0.5f * (wp - wm) / rc;
        const float r = u >= 0.0f ? ry : ambient_density_kg_per_m3_f;
        U_r[Z] = r;
        U_ru[Z] = r * u;
        U_rEs[Z] = calc_rEs_from_Ps(r, u, Ps);
    }

    /*
     *            mic
     *             |
     * +---+     +---+     +-----+ +-----+
     * | 0 | ... | i | ... | L-2 | | L-1 |
     * +---+     +---+     |  Z  | |Ghost|
     *                     +-----+ +-----+
     *
     * y = g (Pi - P0)
     */

    fn float calc_audio_sample()
    {
        const float P0 = g_ambient_pressure_pa;
        return mic_gain_ratio * (static_pressure_pa[calc_cell(mic_position_m)] - P0);
    }

    /*
     * c = sqrt(y Rs Ts)
     *
     *           l
     * n = ceil(--- fs)    v = max(u + c, c / 4)
     *           v
     */

    fn size_t calc_header_delay(const float header_length_m, const float u, const float Ts)
    {
        const float Rs = g_specific_gas_constant_j_per_kg_k;
        const float c = sqrt(gamma_f * Rs * Ts);
        const float v = fmax(u + c, min_pulse_ratio * c);
        return std::ceil(header_length_m / v * g_sample_rate_hz);
    }

    /*
     *         header_length_m
     * port |====|===|==|======|> inlet
     *        t3   t2  t1   t0
     *
     *               Pj
     * u <= 0   T = -----    u = 0
     *              rj Rs
     */

    fn void push_headers()
    {
        for(size_t i = 0; i < inlets; i++)
        {
            const float u = in_velocity_m_per_s[i];
            const float r = in_static_density_kg_per_m3[i];
            const float Ts = in_static_temperature_k[i];
            const size_t j = calc_cell(in_connect_m[i]);
            const float Rs = g_specific_gas_constant_j_per_kg_k;
            const float Tj = calc_static_pressure(j) / (U_r[j] * Rs);
            const float Th = u > 0.0f ? Ts : Tj;
            const float uh = u > 0.0f ? u : 0.0f;
            headers[i].push({ u, r, Ts }, calc_header_delay(in_header_length_m[i], uh, Th));
        }
    }

    fn void pop_headers()
    {
        for(size_t i = 0; i < inlets; i++)
        {
            packet_s packet;
            if(headers[i].pop(packet))
            {
                out_velocity_m_per_s[i] = packet.velocity_m_per_s;
                out_static_density_kg_per_m3[i] = packet.static_density_kg_per_m3;
                out_static_temperature_k[i] = packet.static_temperature_k;
            }
        }
    }

    /*
     *          dt    .   .     .
     * U = U + ---- [ m \ m u \ m H ]
     *          dx
     *
     *      rEs + Ps
     * H = ----------
     *         r
     *
     * u < 0
     *
     *     dt                r              Ps
     * a = ---- |u|    r = -----    Ps = ---------
     *      dx             1 + a          1 + y a
     */

    fn void inject()
    {
        const float dx_m = length_m / (L - 2);
        const float dt_s = g_dt_s / S;
        const float dt_dx = dt_s / dx_m;
        for(size_t i = 0; i < inlets; i++)
        {
            const size_t j = calc_cell(in_connect_m[i]);
            const float u = out_velocity_m_per_s[i];
            if(u >= 0.0f)
            {
                const float Ts = out_static_temperature_k[i];
                const float Rs = g_specific_gas_constant_j_per_kg_k;
                const float r = out_static_density_kg_per_m3[i];
                const float H = (calc_rEs_from_Ts(r, u, Ts) + r * Rs * Ts) / r;
                const float mdot = r * u;
                U_r[j] += dt_dx * mdot;
                U_ru[j] += dt_dx * mdot * u;
                U_rEs[j] += dt_dx * mdot * H;
            }
            else
            {
                const float a = -dt_dx * u;
                const float v = U_ru[j] / U_r[j];
                const float Ps = calc_static_pressure(j) / (1.0f + gamma_f * a);
                const float r = U_r[j] / (1.0f + a);
                U_r[j] = r;
                U_ru[j] = r * v;
                U_rEs[j] = calc_rEs_from_Ps(r, v, Ps);
            }
        }
    }

    /*
     *  F = [ rr \ ruu + Ps \ u(rEs + Ps) ]
     */

    fn void calc_fluxes()
    {
        for(size_t i = 0; i < L; i++)
        {
            const float r = U_r[i];
            const float ru = U_ru[i];
            const float rEs = U_rEs[i];
            const float u = ru / r;
            const float Es = rEs / r;
            const float Ps = calc_Ps_from_Es(r, u, Es);
            F_r[i] = ru;
            F_ru[i] = ru * u + Ps;
            F_rEs[i] = u * (rEs + Ps);
        }
    }

    /*
     *          dt
     * U = U - ---- * [ Ffr - Ffl ]
     *          dx
     */

    fn void calc_conserved()
    {
        const float dx_m = length_m / (L - 2);
        const float dt_s = g_dt_s / S;
        const float dt_dx = dt_s / dx_m;
        for(size_t i = 1; i < L - 1; i++)
        {
            const size_t j = i - 1;
            U_r  [i] -= dt_dx * (Ff_r  [i] - Ff_r  [j]);
            U_ru [i] -= dt_dx * (Ff_ru [i] - Ff_ru [j]);
            U_rEs[i] -= dt_dx * (Ff_rEs[i] - Ff_rEs[j]);
        }
    }

    /*
     *                           1   2
     * Ps = (y - 1) * p * [ E - --- u ]
     *                           2
     */

    fn float calc_static_pressure(const size_t i)
    {
        const float r = U_r[i];
        const float ru = U_ru[i];
        const float rEs = U_rEs[i];
        const float u = ru / r;
        const float Es = rEs / r;
        const float Ps = calc_Ps_from_Es(r, u, Es);
        return Ps;
    }

    fn void calc_static_pressures()
    {
        for(size_t i = 0; i < L; i++)
        {
            const float Ps = calc_static_pressure(i);
            static_pressure_pa[i] = Ps;
        }
    }

    fn void update()
    {
        push_headers();
        pop_headers();
        for(size_t i = 0; i < S; i++)
        {
            inject();
            calc_pipe_closed_left();
            calc_pipe_open_right();
            calc_static_pressures();
            calc_speed_of_sounds();
            calc_absolute_speed_of_sounds();
            calc_fluxes();
            static_cast<D&>(*this).calc_flux_faces();
            calc_conserved();
        }
    }

    fn void calc_speed_of_sounds()
    {
        for(size_t i = 0; i < L; i++)
        {
            const float Ps = static_pressure_pa[i];
            const float C = sqrt(gamma_f * Ps / U_r[i]);
            speed_of_sound_m_per_s[i] = C;
        }
    }

    fn void calc_absolute_speed_of_sounds()
    {
        for(size_t i = 0; i < L; i++)
        {
            const float a = U_ru[i] / U_r[i];
            const float c = speed_of_sound_m_per_s[i];
            absolute_speed_of_sound_m_per_s[i] = fabs(a) + c;
        }
    }
};

/*
 *       1                 1
 * Ff = --- [ Fl + Fr ] - --- alpha * [ Ur - Ul ] alpha = max(|ul| + cl, |ur| + cr)
 *       2                 2
 */

template<size_t W, size_t L, size_t S>
struct rllf_pipe_s: pipe_base_s<W, L, S, rllf_pipe_s<W, L, S>>
{
    fn void calc_flux_faces()
    {
        for(size_t i = 0; i < this->M; i++)
        {
            const size_t j = i + 1;
            const float Al = this->absolute_speed_of_sound_m_per_s[i];
            const float Ar = this->absolute_speed_of_sound_m_per_s[j];
            const float alpha = fmax(Al, Ar);
            this->Ff_r  [i] = 0.5f * ((this->F_r  [i] + this->F_r  [j]) - alpha * (this->U_r  [j] - this->U_r  [i]));
            this->Ff_ru [i] = 0.5f * ((this->F_ru [i] + this->F_ru [j]) - alpha * (this->U_ru [j] - this->U_ru [i]));
            this->Ff_rEs[i] = 0.5f * ((this->F_rEs[i] + this->F_rEs[j]) - alpha * (this->U_rEs[j] - this->U_rEs[i]));
        }
    }
};

/*
 *       Sr Fl - Sl Fr + Sl Sr [ Ur - Ul ]
 * Ff = ----------------------------------- Sl = min(ul - cl, u - c, 0)
 *                   Sr - Sl                Sr = max(ur + cr, u + c, 0)
 */

template<size_t W, size_t L, size_t S>
struct hlle_pipe_s: pipe_base_s<W, L, S, hlle_pipe_s<W, L, S>>
{
    fn void calc_flux_faces()
    {
        for(size_t i = 0; i < this->M; i++)
        {
            const size_t j = i + 1;
            const float rl = this->U_r[i];
            const float rr = this->U_r[j];
            const float ul = this->U_ru[i] / rl;
            const float ur = this->U_ru[j] / rr;
            const float Hl = (this->U_rEs[i] + this->static_pressure_pa[i]) / rl;
            const float Hr = (this->U_rEs[j] + this->static_pressure_pa[j]) / rr;
            const float cl = this->speed_of_sound_m_per_s[i];
            const float cr = this->speed_of_sound_m_per_s[j];
            const float wl = sqrt(rl);
            const float wr = sqrt(rr);
            const float u = (wl * ul + wr * ur) / (wl + wr);
            const float H = (wl * Hl + wr * Hr) / (wl + wr);
            const float c = sqrt((this->gamma_f - 1.0f) * (H - 0.5f * u * u));
            const float Sl = fmin(fmin(ul - cl, u - c), 0.0f);
            const float Sr = fmax(fmax(ur + cr, u + c), 0.0f);
            const float X = 1.0f / (Sr - Sl);
            this->Ff_r  [i] = X * (Sr * this->F_r  [i] - Sl * this->F_r  [j] + Sl * Sr * (this->U_r  [j] - this->U_r  [i]));
            this->Ff_ru [i] = X * (Sr * this->F_ru [i] - Sl * this->F_ru [j] + Sl * Sr * (this->U_ru [j] - this->U_ru [i]));
            this->Ff_rEs[i] = X * (Sr * this->F_rEs[i] - Sl * this->F_rEs[j] + Sl * Sr * (this->U_rEs[j] - this->U_rEs[i]));
        }
    }
};

/*
 * Ff = FK + SK [ U * K - UK ] K = l, SK = min(Sl, 0) when Sm >= 0
 *                             K = r, SK = max(Sr, 0) when Sm < 0
 */

template<size_t W, size_t L, size_t S>
struct hllc_pipe_s: pipe_base_s<W, L, S, hllc_pipe_s<W, L, S>>
{
    fn void calc_flux_faces()
    {
        for(size_t i = 0; i < this->M; i++)
        {
            const size_t j = i + 1;
            const float rl = this->U_r[i];
            const float rr = this->U_r[j];
            const float ul = this->U_ru[i] / rl;
            const float ur = this->U_ru[j] / rr;
            const float pl = this->static_pressure_pa[i];
            const float pr = this->static_pressure_pa[j];
            const float El = this->U_rEs[i];
            const float Er = this->U_rEs[j];
            const float cl = this->speed_of_sound_m_per_s[i];
            const float cr = this->speed_of_sound_m_per_s[j];
            const float Sl = fmin(ul - cl, ur - cr);
            const float Sr = fmax(ul + cl, ur + cr);
            const float Sm = (pr - pl + rl * ul * (Sl - ul) - rr * ur * (Sr - ur)) / (rl * (Sl - ul) - rr * (Sr - ur));
            const float Xl = rl * (Sl - ul) / (Sl - Sm);
            const float Xr = rr * (Sr - ur) / (Sr - Sm);
            const float Usl_rEs = Xl * (El / rl + (Sm - ul) * (Sm + pl / (rl * (Sl - ul))));
            const float Usr_rEs = Xr * (Er / rr + (Sm - ur) * (Sm + pr / (rr * (Sr - ur))));
            const float Slc = fmin(Sl, 0.0f);
            const float Src = fmax(Sr, 0.0f);
            const float Fsl_r   = this->F_r  [i] + Slc * (Xl      - rl);
            const float Fsl_ru  = this->F_ru [i] + Slc * (Xl * Sm - this->U_ru[i]);
            const float Fsl_rEs = this->F_rEs[i] + Slc * (Usl_rEs - El);
            const float Fsr_r   = this->F_r  [j] + Src * (Xr      - rr);
            const float Fsr_ru  = this->F_ru [j] + Src * (Xr * Sm - this->U_ru[j]);
            const float Fsr_rEs = this->F_rEs[j] + Src * (Usr_rEs - Er);
            const bool left = Sm >= 0.0f;
            this->Ff_r  [i] = left ? Fsl_r   : Fsr_r;
            this->Ff_ru [i] = left ? Fsl_ru  : Fsr_ru;
            this->Ff_rEs[i] = left ? Fsl_rEs : Fsr_rEs;
        }
    }
};

#define FLUIDS(X)                       \
    X(chamber_volume_m3)                \
    X(chamber_nozzle_real_flow_area_m2) \
    X(chamber_static_pressure_pa)       \
    X(chamber_static_temperature_k)     \
    X(chamber_mass_kg)                  \
    X(chamber_air_fuel_ratio)           \
    X(nozzle_static_temperature_k)      \
    X(nozzle_static_density_kg_per_m3)  \
    X(nozzle_velocity_m_per_s)          \
    X(nozzle_mach)                      \
    X(nozzle_turbulence_m_per_s)        \

#define PISTONS(X) X(total_torque_n_m)

#define DIAGS(X) FLUIDS(X) PISTONS(X)

enum
{
    #define X(name) g_##name,
    DIAGS(X)
    #undef X
    g_diags_size,
    g_engine_inertia_torque_n_m = g_diags_size,
    g_engine_size,
};

constexpr std::array<std::string_view, g_diags_size> g_signal_names = {
    #define X(name) #name,
    DIAGS(X)
    #undef X
};

struct diags_s
{
    std::vector<std::vector<double>> front = {};
    std::vector<std::vector<double>> back = {};

    diags_s()
    {
        front.resize(g_engine_size);
        back.resize(g_engine_size);
    }
};

struct gain_filter_s
{
    float ratio = 0.0f;

    float filter(const float x)
    {
        return x * ratio;
    }
};

struct clamp_filter_s
{
    float filter(const float x)
    {
        return clamper(x, -1.0f, 1.0f);
    }
};

struct vec3_s
{
    double x = {};
    double y = {};
    double z = {};
};

/*
 * intake_impulse ---+
 *                   +--- mic
 * exhaust_impulse --+
 */

struct room_s
{
    static constexpr float dc_cutoff_hz = 25.0f;
    vec3_s dim = {};
    vec3_s intake_imp = {};
    vec3_s exhaust_imp = {};
    vec3_s mic = {};
    double beta = 0.0;
    int order = 0;
    size_t impulse_size = 0;
    std::vector<float> intake_impulse = {};
    std::vector<float> exhaust_impulse = {};
    highpass_filter_s<float> filter = {};

    room_s()
    {
        filter.set_cutoff_frequency(dc_cutoff_hz);
    }

    /*
     * Images past this bound arrive after the impulse ends.
     */

    int calc_bound(const double side_m) const
    {
        const double reach_m = impulse_size * g_ambient_speed_of_sound_m_per_s / g_sample_rate_hz;
        const int bound = reach_m / (2.0 * side_m) + 2.0;
        return min(bound, order / 2 + 1);
    }

    void generate()
    {
        generate(intake_imp, intake_impulse);
        generate(exhaust_imp, exhaust_impulse);
    }

    void generate(const vec3_s& imp, std::vector<float>& impulse)
    {
        filter.state = {};
        impulse.resize(impulse_size);
        std::fill(impulse.begin(), impulse.end(), 0.0f);
        const int bx = calc_bound(dim.x);
        const int by = calc_bound(dim.y);
        const int bz = calc_bound(dim.z);
        for(int ix = -bx; ix <= bx; ix++)
        for(int iy = -by; iy <= by; iy++)
        for(int iz = -bz; iz <= bz; iz++)
        for(int tx = 0; tx < 2; tx++)
        for(int ty = 0; ty < 2; ty++)
        for(int tz = 0; tz < 2; tz++)
        {
            const int ox = 2 * abs(ix) + tx;
            const int oy = 2 * abs(iy) + ty;
            const int oz = 2 * abs(iz) + tz;
            const int n  = ox + oy + oz;
            if(n > order)
            {
                continue;
            }
            const double px = 2.0 * ix * dim.x + (tx ? -imp.x : imp.x);
            const double py = 2.0 * iy * dim.y + (ty ? -imp.y : imp.y);
            const double pz = 2.0 * iz * dim.z + (tz ? -imp.z : imp.z);
            const double dx = px - mic.x;
            const double dy = py - mic.y;
            const double dz = pz - mic.z;
            const double d = sqrt(dx*dx + dy*dy + dz*dz);
            if(d < 1e-6)
            {
                continue;
            }
            const size_t delay = llround(d / g_ambient_speed_of_sound_m_per_s * g_sample_rate_hz);
            if(delay >= impulse_size)
            {
                continue;
            }
            const float a = pow(beta, n) / d;
            impulse[delay] += a;
        }
        float peak = 0.0f;
        for(float s: impulse)
        {
            peak = max(peak, s);
        }
        for(float& s: impulse)
        {
            s /= peak;
        }
        for(float& s: impulse)
        {
            s = filter.filter(s);
        }
    }
};

struct convolution_filter_s
{
    std::vector<float> impulse = {};
    std::vector<float> history = {};
    size_t head = 0;
    size_t size = 0;
    size_t mask = 0;

    bool is_power_of_two(const size_t n)
    {
        return (n & (n - 1)) == 0;
    }

    void reset(std::vector<float>&& other)
    {
        size = other.size();
        assert(is_power_of_two(size));
        mask = size - 1;
        history.resize(2 * size);
        impulse = std::move(other);
        head = 0;
    }

    /*
     *         N - 1
     *         _____
     *         \
     *  y[n] = /____ h[i] * x[n - i]
     *         i = 0
     */

    fn float filter(const float x)
    {
        history[head] = x;
        history[head + size] = x;
        float y = 0.0f;
        for(size_t i = 0; i < size; i++)
        {
            y += impulse[i] * history[i + head];
        }
        head = (head - 1) & mask;
        return y;
    }
};

template<typename T, size_t N>
requires ((N & (N - 1)) == 0)
struct ring_s
{
    std::array<T, N> self = {};
    std::atomic<size_t> head = 0;
    std::atomic<size_t> tail = 0;

    size_t size() const
    {
        return tail - head;
    }

    void push_back(const T& value)
    {
        self[tail % N] = value;
        tail++;
        head += size() > N;
    }

    void pop_front()
    {
        head += size() > 0;
    }

    T& operator[](const size_t i)
    {
        return self[(head + i) % N];
    }
};

struct producer_s
{
    static constexpr size_t block_size = 200;
    static constexpr size_t queue_size = 4096;
    static constexpr size_t history_size = 4096;
    static constexpr int poll_us = 200;
    static constexpr size_t slowmo_ratio = 120;
    static constexpr size_t slowmo_block_size = 2;
    static constexpr int slowmo_poll_us = 1'000'000 * slowmo_block_size * slowmo_ratio / g_sample_rate_hz;
    static constexpr float fade_step = 1.0f / 2048.0f;
    engine_s* engine = nullptr;
    ring_s<float, queue_size> queue = {};
    ring_s<size_t, history_size> history = {};
    std::vector<size_t> snapshot = {};
    std::vector<float> ready = {};
    float last = 0.0f;
    float level = 1.0f;
    std::atomic<bool> slowmo = false;
    std::mutex history_mutex = {};
    std::atomic<bool> done = false;
    std::thread thread = {};

    producer_s(engine_s* engine)
        : engine(engine)
        {
            snapshot.reserve(history_size);
            ready.reserve(queue_size);
        }

    ~producer_s()
    {
        done = true;
        if(thread.joinable())
        {
            thread.join();
        }
    }

    const std::vector<float>& consume(const size_t samples)
    {
        if(not thread.joinable())
        {
            thread = std::thread(&producer_s::run, this);
        }
        ready.clear();
        for(size_t i = 0; i < samples; i++)
        {
            if(queue.size() > 0)
            {
                last = queue[0];
                queue.pop_front();
            }
            level = clamper(level + (slowmo ? -fade_step : fade_step), 0.0f, 1.0f);
            ready.push_back(level * last);
        }
        if(history_mutex.try_lock())
        {
            history.push_back(queue.size());
            history_mutex.unlock();
        }
        return ready;
    }

    bool produce()
    {
        if(queue.size() + block_size >= queue_size)
        {
            return false;
        }
        engine->run(block_size);
        for(float value: engine->get_audio_signal())
        {
            queue.push_back(value);
        }
        std::lock_guard lock(history_mutex);
        history.push_back(queue.size());
        return true;
    }

    void run()
    {
        auto wake = std::chrono::steady_clock::now();
        while(not done)
        {
            if(slowmo)
            {
                engine->run(slowmo_block_size);
                wake += std::chrono::microseconds(slowmo_poll_us);
                std::this_thread::sleep_until(wake);
                continue;
            }
            if(not produce())
            {
                std::this_thread::sleep_for(std::chrono::microseconds(poll_us));
            }
            wake = std::chrono::steady_clock::now();
        }
    }

    const std::vector<size_t>& get_history()
    {
        std::lock_guard lock(history_mutex);
        snapshot.clear();
        for(size_t i = 0; i < history.size(); i++)
        {
            snapshot.push_back(history[i]);
        }
        return snapshot;
    }
};

template<size_t W, size_t H, size_t PIPE_COUNT_INTAKE, size_t PIPE_COUNT_EXHAUST>
struct mailbox_s
{
    struct alignas(g_cacheline_size)
    {
        std::atomic<double> throttle_open_ratio = 0.0;
        std::atomic<size_t> log_x = -1;
        std::atomic<size_t> log_y = -1;
        std::atomic<bool> injector_enabled = true;
        std::atomic<bool> clutch_engaged = true;
        std::atomic<bool> load_brake_engaged = false;
        std::atomic<size_t> gear = 0;
    }
    in;

    struct alignas(g_cacheline_size)
    {
        std::atomic<size_t> swap_drops = 0;
        std::atomic<double> throttle_open_ratio = 0.0;
        std::atomic<double> load_angular_velocity_r_per_s = 0.0;
        std::atomic<double> engine_angular_velocity_r_per_s = 0.0;
        std::atomic<double> limiter_angular_velocity_r_per_s = 0.0;
        std::atomic<double> load_max_angular_velocity_r_per_s = 0.0;
        std::atomic<double> crankshaft_mass_kg = 0.0;
        std::atomic<double> flywheel_mass_kg = 0.0;
        std::atomic<double> flywheel_radius_m = 0.0;
        std::atomic<double> flywheel_theta_r = 0.0;
        std::atomic<double> load_mass_kg = 0.0;
        std::atomic<double> load_radius_m = 0.0;
        std::atomic<double> load_theta_r = 0.0;
        std::atomic<bool> clutch_engaged = false;
        std::atomic<bool> clutch_disengaged = false;
        std::array<std::array<std::atomic<double>, W>, H> port_flow_area_m2 = {};
        std::array<std::array<std::atomic<double>, W>, H> port_open_ratios = {};
        std::array<std::array<std::atomic<bool>, W>, H> panics = {};
        std::array<std::array<std::atomic<double>, W>, H> chamber_volume_m3 = {};
        std::array<std::atomic<double>, W> pistons_head_radius_m = {};
        std::array<std::atomic<double>, W> pistons_head_height_m = {};
        std::array<std::atomic<double>, W> pistons_pin_y_m = {};
        std::array<std::atomic<double>, W> pistons_connecting_rod_length_m = {};
        std::array<std::atomic<double>, W> pistons_connecting_rod_mass_kg = {};
        std::array<std::atomic<double>, W> pistons_crank_diameter_m = {};
        std::array<std::atomic<double>, W> pistons_pin_phi_r = {};
        std::array<std::atomic<double>, W> pistons_bank_angle_r = {};
        std::array<std::atomic<double>, W> pistons_top_dead_center_m = {};
        std::array<std::atomic<double>, W> pistons_crank_theta_r = {};
        std::array<std::atomic<float>, W> exhausts_connect_m = {};
        std::array<std::atomic<float>, W> exhausts_header_length_m = {};
        std::array<std::atomic<size_t>, W> exhausts_connect_pipe = {};
        std::array<std::atomic<float>, W> intakes_connect_m = {};
        std::array<std::atomic<float>, W> intakes_header_length_m = {};
        std::array<std::atomic<size_t>, W> intakes_connect_pipe = {};
        std::array<std::atomic<float>, PIPE_COUNT_INTAKE> intake_pipes_mic_position_m = {};
        std::array<std::atomic<float>, PIPE_COUNT_INTAKE> intake_pipes_min_static_pressure_pa = {};
        std::array<std::atomic<float>, PIPE_COUNT_INTAKE> intake_pipes_max_static_pressure_pa = {};
        std::array<std::atomic<float>, PIPE_COUNT_EXHAUST> exhaust_pipes_mic_position_m = {};
        std::array<std::atomic<float>, PIPE_COUNT_EXHAUST> exhaust_pipes_min_static_pressure_pa = {};
        std::array<std::atomic<float>, PIPE_COUNT_EXHAUST> exhaust_pipes_max_static_pressure_pa = {};
    }
    out;
};

template<size_t W, size_t H>
struct logger_s
{
    size_t x = -1;
    size_t y = -1;

    bool can_log()
    {
        return x < W and y < H;
    }
};

/*
 * [ ]  ...  [ ] | <- Source
 * [ ]  ...  [ ] | <- Chamber (AUDIO_INTAKE_Y | THROTTLE_Y)
 * [ ]  ...  [ ] H <- Piston (PISTON_Y)
 * [ ]  ...  [ ] | <- Chamber (AUDIO_EXHAUST_Y)
 * [ ]  ...  [ ] | <- Sink
 * +---- W ----+ +
 *
 */

template<
    size_t W,
    size_t H,
    size_t THROTTLE_Y,
    size_t PISTON_Y,
    size_t AUDIO_EXHAUST_Y,
    size_t AUDIO_INTAKE_Y,
    size_t PIPE_CELLS_INTAKE,
    size_t PIPE_CELLS_EXHAUST,
    size_t PIPE_SUBSTEPS_INTAKE,
    size_t PIPE_SUBSTEPS_EXHAUST,
    size_t PIPE_COUNT_INTAKE,
    size_t PIPE_COUNT_EXHAUST,
    size_t THROTTLE_STEPS,
    size_t GEAR_COUNT,
    template<size_t> class PISTONS,
    template<size_t> class CAMS,
    template<size_t> class SPARKPLUGS,
    template<size_t, size_t, size_t> class PIPE>
struct implements_s: engine_s
{
    std::string_view name = {};
    PISTONS<W> pistons = {};
    CAMS<W> inlet_cam = {};
    CAMS<W> outlet_cam = {};
    SPARKPLUGS<W> sparkplugs = {};
    std::array<flow_s<H, PISTON_Y>, W> flows = {};
    injector_s injector = {};
    limiter_s limiter = {};
    throttle_s<THROTTLE_STEPS> throttle = {};
    flywheel_s flywheel = {};
    crankshaft_s crankshaft = {};
    highpass_filter_s<float> intake_dc = {};
    highpass_filter_s<float> exhaust_dc = {};
    gain_filter_s gain = {};
    clamp_filter_s clamp = {};
    room_s room = {};
    convolution_filter_s intake_convolution = {};
    convolution_filter_s exhaust_convolution = {};
    gearbox_s<GEAR_COUNT> gearbox = {};
    clutch_s clutch = {};
    load_s load = {};
    diags_s diags = {};
    logger_s<W, H> logger = {};
    std::array<PIPE<W, PIPE_CELLS_INTAKE, PIPE_SUBSTEPS_INTAKE>, PIPE_COUNT_INTAKE> intake_pipes = {};
    std::array<PIPE<W, PIPE_CELLS_EXHAUST, PIPE_SUBSTEPS_EXHAUST>, PIPE_COUNT_EXHAUST> exhaust_pipes = {};
    std::array<piston_connect_s, W> exhaust_connects = {};
    std::array<piston_connect_s, W> intake_connects = {};
    std::array<double, W> nozzle_jet_turbulence_m_per_s = {};
    std::vector<float> audio_signal = {};
    std::vector<float> audio_signal_front = {};
    mailbox_s<W, H, PIPE_COUNT_INTAKE, PIPE_COUNT_EXHAUST> mailbox = {};
    std::array<std::vector<float>, PIPE_COUNT_INTAKE> intake_pipe_static_pressures_pa = {};
    std::array<std::vector<float>, PIPE_COUNT_EXHAUST> exhaust_pipe_static_pressures_pa = {};
    std::mutex swap_mutex = {};
    producer_s producer = { this };

    void log_logger()
    {
        if(logger.can_log())
        {
            #define X(name) diags.back[g_##name].push_back(flows[logger.x].name[logger.y]);
            FLUIDS(X)
            #undef X
            if(logger.y == PISTON_Y)
            {
                #define X(name) diags.back[g_##name].push_back(pistons.name[logger.x]);
                PISTONS(X)
                #undef X
            }
            diags.back[g_engine_inertia_torque_n_m].push_back(pistons.calc_engine_inertia_torque());
        }
    }

    fn void broadcast_state()
    {
        inlet_cam.flywheel_theta_r = flywheel.theta_r;
        outlet_cam.flywheel_theta_r = flywheel.theta_r;
        pistons.flywheel_theta_r = flywheel.theta_r;
        sparkplugs.flywheel_theta_r = flywheel.theta_r;
        pistons.flywheel_angular_velocity_r_per_s = flywheel.angular_velocity_r_per_s;
        limiter.flywheel_angular_velocity_r_per_s = flywheel.angular_velocity_r_per_s;
        inlet_cam.flywheel_angular_velocity_r_per_s = flywheel.angular_velocity_r_per_s;
        outlet_cam.flywheel_angular_velocity_r_per_s = flywheel.angular_velocity_r_per_s;
        for(size_t x = 0; x < W; x++)
        {
            flows[x].chamber_nozzle_open_ratio[PISTON_Y - 1] = inlet_cam.open_ratio[x];
            flows[x].chamber_nozzle_open_ratio[PISTON_Y + 0] = outlet_cam.open_ratio[x];
            flows[x].chamber_nozzle_open_ratio[THROTTLE_Y] = throttle.mapping.at(limiter.limiting ? 0.0 : throttle.open_ratio);
            flows[x].piston_injector_enabled = injector.enabled;
            flows[x].piston_chamber_radius_m = pistons.diameter_m[x] / 2.0;
            flows[x].chamber_volume_m3[PISTON_Y] = pistons.volumes_m3[x];
            pistons.chamber_static_pressure_pa[x] = flows[x].chamber_static_pressure_pa[PISTON_Y];
        }
    }

    void log_volumes()
    {
        for(size_t x = 0; x < W; x++)
        {
            flows[x].chamber_prev_volume_m3 = flows[x].chamber_volume_m3;
        }
    }

    fn void reset_chambers()
    {
        for(size_t x = 0; x < W; x++)
        {
            flows[x].calc_chamber_ambients();
            flows[x].seed_nozzle_noises(x);
        }
    }

    void reset() override
    {
        pistons.calc_volumetrics();
        broadcast_state();
        log_volumes();
        reset_chambers();
        post_mail(0);
        room.generate();
        intake_convolution.reset(std::move(room.intake_impulse));
        exhaust_convolution.reset(std::move(room.exhaust_impulse));
    }

    void copy_pipes()
    {
        for(size_t i = 0; i < PIPE_COUNT_INTAKE; i++)
        {
            const auto& intake = intake_pipes[i].static_pressure_pa;
            intake_pipe_static_pressures_pa[i].assign(intake.begin(), intake.end());
        }
        for(size_t i = 0; i < PIPE_COUNT_EXHAUST; i++)
        {
            const auto& exhaust = exhaust_pipes[i].static_pressure_pa;
            exhaust_pipe_static_pressures_pa[i].assign(exhaust.begin(), exhaust.end());
        }
    }

    bool diags_swap()
    {
        if(logger.can_log())
        {
            if(swap_mutex.try_lock())
            {
                for(size_t i = 0; i < diags.front.size(); i++)
                {
                    std::swap(diags.front[i], diags.back[i]);
                }
                for(auto& line: diags.back)
                {
                    line.clear();
                }
                copy_pipes();
                swap_mutex.unlock();
                return true;
            }
            else
            {
                for(auto& line: diags.back)
                {
                    line.clear();
                }
                return false;
            }
        }
        return false;
    }

    void audio_swap()
    {
        if(swap_mutex.try_lock())
        {
            audio_signal_front = audio_signal;
            if(producer.slowmo)
            {
                copy_pipes();
            }
            swap_mutex.unlock();
        }
    }

    /*
     *              A_valve
     * u'_in = u' -----------
     *              A_audio
     */

    void calc_jet_turbulences()
    {
        for(size_t x = 0; x < W; x++)
        {
            const auto& flow = flows[x];
            const double Av = flow.chamber_nozzle_real_flow_area_m2[PISTON_Y];
            const double Aa = flow.chamber_nozzle_flow_area_m2[AUDIO_EXHAUST_Y];
            nozzle_jet_turbulence_m_per_s[x] = flow.nozzle_turbulence_m_per_s[PISTON_Y] * Av / Aa;
        }
    }

    void connect_pipe(auto& pipes, const piston_connect_s& connect, const float u, const float Ts, const float r)
    {
        auto& pipe = pipes[connect.pipe];
        const size_t j = pipe.inlets++;
        pipe.in_connect_m[j] = connect.connect_m;
        pipe.in_header_length_m[j] = connect.header_length_m;
        pipe.in_velocity_m_per_s[j] = u;
        pipe.in_static_temperature_k[j] = Ts;
        pipe.in_static_density_kg_per_m3[j] = r;
    }

    /*
     *                  A_nozzle
     * u = -(u_n + u') ----------
     *                   A_port
     */

    void connect_intake(const size_t x)
    {
        const auto& flow = flows[x];
        const double An = flow.chamber_nozzle_real_flow_area_m2[AUDIO_INTAKE_Y];
        const double Ap = flow.chamber_nozzle_flow_area_m2[PISTON_Y - 1];
        const double u = flow.nozzle_velocity_m_per_s[AUDIO_INTAKE_Y] + flow.nozzle_turbulence_m_per_s[AUDIO_INTAKE_Y];
        const double Ts = flow.nozzle_static_temperature_k[AUDIO_INTAKE_Y];
        const double r = flow.nozzle_static_density_kg_per_m3[AUDIO_INTAKE_Y];
        connect_pipe(intake_pipes, intake_connects[x], -u * An / Ap, Ts, r);
    }

    void connect_exhaust(const size_t x)
    {
        const auto& flow = flows[x];
        const double u = flow.nozzle_velocity_m_per_s[AUDIO_EXHAUST_Y] + nozzle_jet_turbulence_m_per_s[x];
        const double Ts = flow.nozzle_static_temperature_k[AUDIO_EXHAUST_Y];
        const double r = flow.nozzle_static_density_kg_per_m3[AUDIO_EXHAUST_Y];
        connect_pipe(exhaust_pipes, exhaust_connects[x], u, Ts, r);
    }

    void update_pipe()
    {
        for(auto& pipe: intake_pipes)
        {
            pipe.inlets = 0;
        }
        for(auto& pipe: exhaust_pipes)
        {
            pipe.inlets = 0;
        }
        for(size_t x = 0; x < W; x++)
        {
            connect_intake(x);
            connect_exhaust(x);
        }
        for(auto& pipe: intake_pipes)
        {
            pipe.update();
        }
        for(auto& pipe: exhaust_pipes)
        {
            pipe.update();
        }
    }

    void update_throttle()
    {
        throttle.update();
    }

    void update_limiter()
    {
        limiter.update();
    }

    double calc_engine_moment_of_inertia()
    {
        double I = 0.0;
        for(size_t x = 0; x < W; x++)
        {
            I += pistons.moment_of_inertia_kg_m2[x];
        }
        I += crankshaft.moment_of_inertia_kg_m2;
        I += flywheel.moment_of_inertia_kg_m2;
        return I;
    }

    double calc_engine_torque()
    {
        double T = 0.0;
        for(size_t x = 0; x < W; x++)
        {
            T += pistons.total_torque_n_m[x];
        }
        return T;
    }

    /*
     *   engine          clutch          gearbox        load
     * +--------+     +----------+     +-------+     +--------+
     * | Il, wl | --- | Tt(N wr) | --- |   N   | --- | Ir, wr |
     * +--------+     +----------+     +-------+     +--------+
     *
     *       Tl - Tt             Tr + N Tt
     * al = ---------      ar = -----------
     *          Il                   Ir
     */

    void update_drivetrain()
    {
        crankshaft.update();
        flywheel.update();
        load.update();
        const double N = gearbox.lookup_gear_ratio();
        if(N == 0.0)
        {
            clutch.engaged = false;
        }
        const double Il = calc_engine_moment_of_inertia();
        const double Tl = calc_engine_torque();
        const double wl = flywheel.angular_velocity_r_per_s;
        const double Ir = load.moment_of_inertia_kg_m2;
        const double Tr = load.total_torque_n_m;
        const double wr = load.angular_velocity_r_per_s;
        const double I = 1.0 / (1.0 / Il + N * N / Ir);
        const double Tt = clutch.calc_torque(wl, N * wr, I);
        const double al = (Tl - Tt) / Il;
        const double ar = (Tr + N * Tt) / Ir;
        crankshaft.accelerate(al);
        flywheel.accelerate(al);
        load.accelerate(ar);
        flywheel.turn();
    }

    void update_cams()
    {
        inlet_cam.update();
        outlet_cam.update();
    }

    void update_sparkplugs()
    {
        sparkplugs.update();
    }

    void update_pistons()
    {
        pistons.update();
    }

    void update_ignition()
    {
        for(size_t x = 0; x < W; x++)
        {
            if(sparkplugs.rising_edge[x])
            {
                flows[x].ignite_piston_chamber();
            }
        }
    }

    void update_flows()
    {
        for(size_t x = 0; x < W; x++)
        {
            flows[x].update();
        }
    }

    /*
     * p' = Ps - P0
     *
     * intake pipes --- dc --+
     *                       + --- room --- gain --- clamp
     * exhaust pipes -- dc --+
     */

    float calc_audio_sample()
    {
        float intake = 0.0f;
        float exhaust = 0.0f;
        for(auto& pipe: intake_pipes)
        {
            intake += pipe.calc_audio_sample();
        }
        for(auto& pipe: exhaust_pipes)
        {
            exhaust += pipe.calc_audio_sample();
        }
        intake = intake_convolution.filter(intake_dc.filter(intake));
        exhaust = exhaust_convolution.filter(exhaust_dc.filter(exhaust));
        float x = intake + exhaust;
        x = gain.filter(x);
        x = clamp.filter(x);
        return x;
    }

    void collect_mail()
    {
        throttle.target_ratio = mailbox.in.throttle_open_ratio;
        logger.x = mailbox.in.log_x;
        logger.y = mailbox.in.log_y;
        injector.enabled = mailbox.in.injector_enabled;
        gearbox.gear = mailbox.in.gear;
        clutch.engaged = mailbox.in.clutch_engaged;
        load.brake_engaged = mailbox.in.load_brake_engaged;
        audio_signal.clear();
    }

    void post_mail(const size_t swap_drops)
    {
        mailbox.out.throttle_open_ratio = throttle.open_ratio;
        mailbox.out.limiter_angular_velocity_r_per_s = limiter.max_angular_velocity_r_per_s;
        mailbox.out.load_max_angular_velocity_r_per_s = load.max_angular_velocity_r_per_s;
        mailbox.out.load_angular_velocity_r_per_s = load.angular_velocity_r_per_s;
        mailbox.out.engine_angular_velocity_r_per_s = flywheel.angular_velocity_r_per_s;
        mailbox.out.crankshaft_mass_kg = crankshaft.mass_kg;
        mailbox.out.flywheel_mass_kg = flywheel.mass_kg;
        mailbox.out.flywheel_radius_m = flywheel.radius_m;
        mailbox.out.flywheel_theta_r = flywheel.theta_r;
        mailbox.out.load_mass_kg = load.mass_kg;
        mailbox.out.load_radius_m = load.radius_m;
        mailbox.out.load_theta_r = load.theta_r;
        mailbox.out.clutch_engaged = clutch.engaged;
        mailbox.out.clutch_disengaged = not clutch.engaged;
        for(size_t y = 0; y < H; y++)
        for(size_t x = 0; x < W; x++)
        {
            mailbox.out.port_flow_area_m2[y][x] = flows[x].chamber_nozzle_flow_area_m2[y];
            mailbox.out.port_open_ratios[y][x] = flows[x].chamber_nozzle_open_ratio[y];
            mailbox.out.panics[y][x] = flows[x].panic[y];
            mailbox.out.chamber_volume_m3[y][x] = flows[x].chamber_volume_m3[y];
        }
        for(size_t x = 0; x < W; x++)
        {
            mailbox.out.pistons_head_radius_m[x] = pistons.diameter_m[x] / 2.0;
            mailbox.out.pistons_head_height_m[x] = 2.0 * pistons.head_compression_height_m[x];
            mailbox.out.pistons_pin_y_m[x] = pistons.pin_y_m[x];
            mailbox.out.pistons_connecting_rod_length_m[x] = pistons.connecting_rod_length_m[x];
            mailbox.out.pistons_connecting_rod_mass_kg[x] = pistons.connecting_rod_mass_kg[x];
            mailbox.out.pistons_crank_diameter_m[x] = 2.0 * pistons.crank_throw_length_m[x];
            mailbox.out.pistons_pin_phi_r[x] = pistons.pin_phi_r[x];
            mailbox.out.pistons_bank_angle_r[x] = pistons.bank_angle_r[x];
            mailbox.out.pistons_crank_theta_r[x] = pistons.theta_r[x];
            mailbox.out.pistons_top_dead_center_m[x] = pistons.connecting_rod_length_m[x] + pistons.crank_throw_length_m[x] + pistons.head_compression_height_m[x];
            mailbox.out.exhausts_connect_m[x] = exhaust_connects[x].connect_m;
            mailbox.out.exhausts_header_length_m[x] = exhaust_connects[x].header_length_m;
            mailbox.out.exhausts_connect_pipe[x] = exhaust_connects[x].pipe;
            mailbox.out.intakes_connect_m[x] = intake_connects[x].connect_m;
            mailbox.out.intakes_header_length_m[x] = intake_connects[x].header_length_m;
            mailbox.out.intakes_connect_pipe[x] = intake_connects[x].pipe;
        }
        for(size_t i = 0; i < PIPE_COUNT_INTAKE; i++)
        {
            mailbox.out.intake_pipes_mic_position_m[i] = intake_pipes[i].mic_position_m;
            mailbox.out.intake_pipes_min_static_pressure_pa[i] = intake_pipes[i].min_static_pressure_pa;
            mailbox.out.intake_pipes_max_static_pressure_pa[i] = intake_pipes[i].max_static_pressure_pa;
        }
        for(size_t i = 0; i < PIPE_COUNT_EXHAUST; i++)
        {
            mailbox.out.exhaust_pipes_mic_position_m[i] = exhaust_pipes[i].mic_position_m;
            mailbox.out.exhaust_pipes_min_static_pressure_pa[i] = exhaust_pipes[i].min_static_pressure_pa;
            mailbox.out.exhaust_pipes_max_static_pressure_pa[i] = exhaust_pipes[i].max_static_pressure_pa;
        }
        mailbox.out.swap_drops += swap_drops;
        audio_swap();
    }

    void run(size_t steps) override
    {
        size_t swap_drops = 0;
        collect_mail();
        while(steps--)
        {
            update_cams();
            if(flywheel.otto_cycled())
            {
                if(not diags_swap())
                {
                    swap_drops++;
                }
            }
            update_sparkplugs();
            update_ignition();
            update_flows();
            update_pistons();
            update_throttle();
            update_limiter();
            update_drivetrain();
            calc_jet_turbulences();
            update_pipe();
            log_logger();
            log_volumes();
            broadcast_state();
            const float sample = calc_audio_sample();
            audio_signal.push_back(sample);
        }
        post_mail(swap_drops);
    }

    void                          set_logger                              (const size_t x, const size_t y)       override { mailbox.in.log_x = x; mailbox.in.log_y = y;                            }
    void                          set_swap_lock_on                        ()                                     override { swap_mutex.lock();                                                     }
    void                          set_swap_lock_off                       ()                                     override { swap_mutex.unlock();                                                   }
    void                          set_slowmo_on                           ()                                     override { producer.slowmo = true;                                                }
    void                          set_slowmo_off                          ()                                     override { producer.slowmo = false;                                               }
    void                          set_throttle                            (const double open_ratio)              override { mailbox.in.throttle_open_ratio = open_ratio;                           }
    void                          set_injection_on                        ()                                     override { mailbox.in.injector_enabled = true;                                    }
    void                          set_injection_off                       ()                                     override { mailbox.in.injector_enabled = false;                                   }
    void                          engage_clutch                           ()                                     override { mailbox.in.clutch_engaged = true;                                      }
    void                          disengage_clutch                        ()                                     override { mailbox.in.clutch_engaged = false;                                     }
    void                          engage_load_brake                       ()                                     override { mailbox.in.load_brake_engaged = true;                                  }
    void                          disengage_load_brake                    ()                                     override { mailbox.in.load_brake_engaged = false;                                 }
    void                          increment_gear                          ()                                     override { if(mailbox.in.gear < gearbox.last_gear) mailbox.in.gear++;             }
    void                          decrement_gear                          ()                                     override { if(mailbox.in.gear != 0) mailbox.in.gear--;                            }
    std::string_view              get_name                                ()                               const override { return name;                                                           }
    size_t                        get_width                               ()                               const override { return W;                                                              }
    size_t                        get_height                              ()                               const override { return H;                                                              }
    size_t                        get_source_y                            ()                               const override { return 0;                                                              }
    size_t                        get_sink_y                              ()                               const override { return H - 1;                                                          }
    size_t                        get_intake_pipe_count                   ()                               const override { return PIPE_COUNT_INTAKE;                                              }
    size_t                        get_exhaust_pipe_count                  ()                               const override { return PIPE_COUNT_EXHAUST;                                             }
    float                         get_intake_pipe_length_m                (const size_t pipe)              const override { return intake_pipes[pipe].length_m;                                    }
    float                         get_intake_pipe_mic_position_m          (const size_t pipe)              const override { return mailbox.out.intake_pipes_mic_position_m[pipe];                  }
    float                         get_intake_pipe_min_static_pressure_pa  (const size_t pipe)              const override { return mailbox.out.intake_pipes_min_static_pressure_pa[pipe];          }
    float                         get_intake_pipe_max_static_pressure_pa  (const size_t pipe)              const override { return mailbox.out.intake_pipes_max_static_pressure_pa[pipe];          }
    float                         get_exhaust_pipe_length_m               (const size_t pipe)              const override { return exhaust_pipes[pipe].length_m;                                   }
    float                         get_exhaust_pipe_mic_position_m         (const size_t pipe)              const override { return mailbox.out.exhaust_pipes_mic_position_m[pipe];                 }
    float                         get_exhaust_pipe_min_static_pressure_pa (const size_t pipe)              const override { return mailbox.out.exhaust_pipes_min_static_pressure_pa[pipe];         }
    float                         get_exhaust_pipe_max_static_pressure_pa (const size_t pipe)              const override { return mailbox.out.exhaust_pipes_max_static_pressure_pa[pipe];         }
    size_t                        get_intake_pipe_cells                   ()                               const override { return PIPE_CELLS_INTAKE;                                              }
    size_t                        get_exhaust_pipe_cells                  ()                               const override { return PIPE_CELLS_EXHAUST;                                             }
    size_t                        get_piston_y                            ()                               const override { return PISTON_Y;                                                       }
    size_t                        get_audio_exhaust_y                     ()                               const override { return AUDIO_EXHAUST_Y;                                                }
    size_t                        get_throttle_y                          ()                               const override { return THROTTLE_Y;                                                     }
    size_t                        get_bytes                               ()                               const override { return sizeof *this;                                                   }
    size_t                        get_signal_count                        ()                               const override { return std::size(g_signal_names);                                      }
    size_t                        get_max_gear                            ()                               const override { return GEAR_COUNT - 1;                                                 }
    size_t                        get_gear                                ()                               const override { return mailbox.in.gear;                                                }
    double                        get_throttle                            ()                               const override { return mailbox.in.throttle_open_ratio;                                 }
    double                        get_throttle_open_ratio                 ()                               const override { return mailbox.out.throttle_open_ratio;                                }
    double                        get_load_angular_velocity_r_per_s       ()                               const override { return mailbox.out.load_angular_velocity_r_per_s;                      }
    double                        get_engine_angular_velocity_r_per_s     ()                               const override { return mailbox.out.engine_angular_velocity_r_per_s;                    }
    size_t                        get_swap_drops                          ()                               const override { return mailbox.out.swap_drops;                                         }
    double                        get_port_flow_area_m2                   (const size_t x, const size_t y) const override { return mailbox.out.port_flow_area_m2[y][x];                            }
    double                        get_port_open_ratio                     (const size_t x, const size_t y) const override { return mailbox.out.port_open_ratios[y][x];                             }
    bool                          get_panic                               (const size_t x, const size_t y) const override { return mailbox.out.panics[y][x];                                       }
    double                        get_chamber_volume_m3                   (const size_t x, const size_t y) const override { return mailbox.out.chamber_volume_m3[y][x];                            }
    double                        get_piston_head_radius_m                (const size_t x)                 const override { return mailbox.out.pistons_head_radius_m[x];                           }
    double                        get_piston_head_height_m                (const size_t x)                 const override { return mailbox.out.pistons_head_height_m[x];                           }
    double                        get_piston_pin_y_m                      (const size_t x)                 const override { return mailbox.out.pistons_pin_y_m[x];                                 }
    double                        get_piston_connecting_rod_length_m      (const size_t x)                 const override { return mailbox.out.pistons_connecting_rod_length_m[x];                 }
    double                        get_piston_connecting_rod_mass_kg       (const size_t x)                 const override { return mailbox.out.pistons_connecting_rod_mass_kg[x];                  }
    double                        get_piston_crank_diameter_m             (const size_t x)                 const override { return mailbox.out.pistons_crank_diameter_m[x];                        }
    double                        get_piston_top_dead_center              (const size_t x)                 const override { return mailbox.out.pistons_top_dead_center_m[x];                       }
    double                        get_piston_pin_phi_r                    (const size_t x)                 const override { return mailbox.out.pistons_pin_phi_r[x];                               }
    double                        get_piston_bank_angle_r                 (const size_t x)                 const override { return mailbox.out.pistons_bank_angle_r[x];                            }
    double                        get_piston_crank_theta_r                (const size_t x)                 const override { return mailbox.out.pistons_crank_theta_r[x];                           }
    float                         get_exhaust_connect_m                   (const size_t x)                 const override { return mailbox.out.exhausts_connect_m[x];                              }
    float                         get_exhaust_header_length_m             (const size_t x)                 const override { return mailbox.out.exhausts_header_length_m[x];                        }
    size_t                        get_exhaust_connect_pipe                (const size_t x)                 const override { return mailbox.out.exhausts_connect_pipe[x];                           }
    size_t                        get_audio_intake_y                      ()                               const override { return AUDIO_INTAKE_Y;                                                 }
    float                         get_intake_connect_m                    (const size_t x)                 const override { return mailbox.out.intakes_connect_m[x];                               }
    float                         get_intake_header_length_m              (const size_t x)                 const override { return mailbox.out.intakes_header_length_m[x];                         }
    size_t                        get_intake_connect_pipe                 (const size_t x)                 const override { return mailbox.out.intakes_connect_pipe[x];                            }
    double                        get_crankshaft_mass_kg                  ()                               const override { return mailbox.out.crankshaft_mass_kg;                                 }
    double                        get_flywheel_mass_kg                    ()                               const override { return mailbox.out.flywheel_mass_kg;                                   }
    double                        get_flywheel_radius_m                   ()                               const override { return mailbox.out.flywheel_radius_m;                                  }
    double                        get_flywheel_theta_r                    ()                               const override { return mailbox.out.flywheel_theta_r;                                   }
    double                        get_load_mass_kg                        ()                               const override { return mailbox.out.load_mass_kg;                                       }
    double                        get_load_radius_m                       ()                               const override { return mailbox.out.load_radius_m;                                      }
    double                        get_load_theta_r                        ()                               const override { return mailbox.out.load_theta_r;                                       }
    double                        get_load_max_angular_velocity_r_per_s   ()                               const override { return mailbox.out.load_max_angular_velocity_r_per_s;                  }
    double                        get_limiter_angular_velocity_r_per_s    ()                               const override { return mailbox.out.limiter_angular_velocity_r_per_s;                   }
    bool                          get_clutch_engaged                      ()                               const override { return mailbox.out.clutch_engaged;                                     }
    bool                          get_clutch_disengaged                   ()                               const override { return mailbox.out.clutch_disengaged;                                  }
    std::string_view              get_signal_name                         (const size_t index)             const override { return g_signal_names[index];                                          }
    const std::vector<double>&    get_signal                              (const size_t index)             const override { return diags.front[index];                                             }
    const std::vector<double>&    get_static_temperature_signal_k         ()                               const override { return get_signal(g_chamber_static_temperature_k);                     }
    const std::vector<double>&    get_static_pressure_signal_pa           ()                               const override { return get_signal(g_chamber_static_pressure_pa);                       }
    const std::vector<double>&    get_volume_signal_m3                    ()                               const override { return get_signal(g_chamber_volume_m3);                                }
    const std::vector<double>&    get_engine_inertia_torque_signal_n_m    ()                               const override { return get_signal(g_engine_inertia_torque_n_m);                        }
    const std::vector<float>&     get_audio_signal                        ()                               const override { return audio_signal;                                                   }
    const std::vector<float>&     get_audio_signal_front                  ()                               const override { return audio_signal_front;                                             }
    const std::vector<float>&     get_intake_pipe_pressure_signal         (const size_t pipe)              const override { return intake_pipe_static_pressures_pa[pipe];                          }
    const std::vector<float>&     get_exhaust_pipe_pressure_signal        (const size_t pipe)              const override { return exhaust_pipe_static_pressures_pa[pipe];                         }
    const std::vector<float>&     get_intake_impulse_signal               ()                               const override { return intake_convolution.impulse;                                     }
    const std::vector<float>&     get_exhaust_impulse_signal              ()                               const override { return exhaust_convolution.impulse;                                    }
    std::tuple<float,float,float> get_room_dimensions_m                   ()                               const override { return { room.dim.x, room.dim.y, room.dim.z };                         }
    std::tuple<float,float,float> get_mic_position                        ()                               const override { return { room.mic.x, room.mic.y, room.mic.z };                         }
    std::tuple<float,float,float> get_intake_impulse_position             ()                               const override { return { room.intake_imp.x, room.intake_imp.y, room.intake_imp.z };    }
    std::tuple<float,float,float> get_exhaust_impulse_position            ()                               const override { return { room.exhaust_imp.x, room.exhaust_imp.y, room.exhaust_imp.z }; }
    const std::vector<float>&     consume                                 (const size_t frames)                  override { return producer.consume(frames);                                       }
    const std::vector<size_t>&    get_buffer_size_history                 ()                                     override { return producer.get_history();                                         }
};

struct i4_2000cc_s: implements_s<4, 5, 0, 2, 3, 1, 100, 200, 4, 8, 1, 1, 4, 7, inline_pistons_s, cams_s, sparkplugs_s, hllc_pipe_s>
{
    i4_2000cc_s()
    {
        this->name = "I4 2000cc";
        this->room.dim = { 5.82, 2.71, 5.81 };
        this->room.intake_imp = { 4.04, 0.22, 4.18 };
        this->room.exhaust_imp = { 4.72, 0.24, 4.71 };
        this->room.mic = { 4.34, 0.38, 4.34 };
        this->room.beta = 0.91;
        this->room.order = 256;
        this->room.impulse_size = 8192;
        this->gearbox.ratios = { 0.0, 13.41, 8.73, 6.23, 4.72, 3.77, 3.03 };
        this->clutch.frequency_hz = 5.5;
        this->clutch.damping_ratio = 0.20;
        this->clutch.capacity_n_m = 450.0;
        this->limiter.max_angular_velocity_r_per_s = 800.0;
        this->limiter.limit_time_s = 0.12;
        this->load.mass_kg = 2110.0;
        this->load.radius_m = 0.360;
        this->load.rod_friction_n_m_s_per_r = 3.5;
        this->load.brake_friction_n_m_s_per_r = 50.0;
        this->load.max_angular_velocity_r_per_s = 250.0;
        this->load.angular_velocity_r_per_s = 20.0;
        this->flywheel.mass_kg = 7.5;
        this->flywheel.radius_m = 0.140;
        this->flywheel.angular_velocity_r_per_s = 300.0;
        this->crankshaft.mass_kg = 16.0;
        this->crankshaft.radius_m = 0.075;
        this->pistons.diameter_m.fill(0.0860);
        this->pistons.crank_throw_length_m.fill(0.0430);
        this->pistons.connecting_rod_length_m.fill(0.1390);
        this->pistons.connecting_rod_mass_kg.fill(0.400);
        this->pistons.head_mass_density_kg_per_m3.fill(2700.0);
        this->pistons.head_compression_height_m.fill(0.015);
        this->pistons.head_clearance_height_m.fill(0.0086);
        this->pistons.friction_n_m_s2_per_r2.fill(0.00002);
        this->inlet_cam.ramp_theta_r.fill(g_pi_r * 0.95);
        this->outlet_cam.ramp_theta_r.fill(g_pi_r * 0.90);
        double theta0_r = 0.0;
        for(const size_t i: { 0, 2, 3, 1 })
        {
            this->pistons.theta0_r[i] = theta0_r;
            this->inlet_cam.engage_theta_r[i]  = theta0_r + g_otto_intake_cycle_r - 0.75;
            this->sparkplugs.engage_theta_r[i] = theta0_r + g_otto_combustion_cycle_r - 0.2;
            this->outlet_cam.engage_theta_r[i] = theta0_r + g_otto_exhaust_cycle_r - 0.48;
            theta0_r += g_otto_cycle_r / get_width();
        }
        for(auto& flow: this->flows)
        {
            flow.turbulence_ratio = 0.15;
            flow.chamber_nozzle_open_ratio.fill(1.0);
            flow.chamber_nozzle_flow_area_m2 = {
                0.0005,
                0.0035,
                0.0025,
                0.0080,
            };
        }
        this->throttle.mapping.table = { 0.0003, 0.02, 0.08, 1.0 };
        this->throttle.ramp_time_s = 0.05;

        /*
         * ex   0     1     2     3
         *      |     |     |     |
         *    |=+=====+=====+=====+========>
         *       96 mm
         *
         * in |=+=====+=====+=====+====== throttle
         *      |     |     |     |
         *      0     1     2     3
         */

        exhaust_connects = {{
            { 0, 0.000f, 0.45 },
            { 0, 0.096f, 0.35 },
            { 0, 0.192f, 0.35 },
            { 0, 0.288f, 0.45 }
        }};
        intake_connects = {{
            { 0, 0.000f, 0.25 },
            { 0, 0.096f, 0.25 },
            { 0, 0.192f, 0.25 },
            { 0, 0.288f, 0.25 }
        }};
        flows[0].chamber_volume_m3 = { 9999.0, 0.00150, 0.000, 0.00169, 9999.0 };
        flows[1].chamber_volume_m3 = { 9999.0, 0.00150, 0.000, 0.00131, 9999.0 };
        flows[2].chamber_volume_m3 = { 9999.0, 0.00150, 0.000, 0.00131, 9999.0 };
        flows[3].chamber_volume_m3 = { 9999.0, 0.00150, 0.000, 0.00169, 9999.0 };
        {
            auto& pipe = exhaust_pipes[0];
            pipe.length_m = 1.03f;
            pipe.mic_position_m = 1.00f;
            pipe.mic_gain_ratio = 0.60f;
            pipe.outlet_loss_ratio = 0.10f;
            pipe.min_static_pressure_pa = 100000.0f;
            pipe.max_static_pressure_pa = 160000.0f;
        }
        {
            auto& pipe = intake_pipes[0];
            pipe.length_m = 0.71f;
            pipe.mic_position_m = 0.68f;
            pipe.mic_gain_ratio = 0.99f;
            pipe.outlet_loss_ratio = 0.10f;
            pipe.min_static_pressure_pa = 130000.0f;
            pipe.max_static_pressure_pa = 150000.0f;
        }
        this->intake_dc.set_cutoff_frequency(8.0);
        this->exhaust_dc.set_cutoff_frequency(8.0);
        this->gain.ratio = 0.00002;
    }
};

struct v6_3700cc_s: implements_s<6, 5, 0, 2, 3, 1, 128, 128, 4, 4, 1, 2, 4, 7, v_pistons_s, cams_s, sparkplugs_s, hllc_pipe_s>
{
    v6_3700cc_s()
    {
        this->name = "V6 3700cc";
        this->room.dim = { 6.10, 2.70, 7.90 };
        this->room.intake_imp = { 3.52, 0.26, 2.52 };
        this->room.exhaust_imp = { 2.78, 0.29, 2.77 };
        this->room.mic = { 2.94, 0.33, 2.52 };
        this->room.beta = 0.89;
        this->room.order = 256;
        this->room.impulse_size = 8192;
        this->gearbox.ratios = { 0.0, 14.01, 8.58, 6.00, 4.69, 3.69, 2.93 };
        this->clutch.frequency_hz = 5.5;
        this->clutch.damping_ratio = 0.20;
        this->clutch.capacity_n_m = 700.0;
        this->limiter.max_angular_velocity_r_per_s = 800.0;
        this->limiter.limit_time_s = 0.12;
        this->load.mass_kg = 2574.0;
        this->load.radius_m = 0.360;
        this->load.rod_friction_n_m_s_per_r = 4.0;
        this->load.brake_friction_n_m_s_per_r = 60.0;
        this->load.max_angular_velocity_r_per_s = 250.0;
        this->load.angular_velocity_r_per_s = 20.0;
        this->flywheel.mass_kg = 12.0;
        this->flywheel.radius_m = 0.140;
        this->flywheel.angular_velocity_r_per_s = 200.0;
        this->crankshaft.mass_kg = 22.0;
        this->crankshaft.radius_m = 0.075;
        this->pistons.v_angle_r = g_pi_r / 3.0;
        this->pistons.diameter_m.fill(0.0955);
        this->pistons.crank_throw_length_m.fill(0.0430);
        this->pistons.connecting_rod_length_m.fill(0.1495);
        this->pistons.connecting_rod_mass_kg.fill(0.575);
        this->pistons.head_mass_density_kg_per_m3.fill(2700.0);
        this->pistons.head_compression_height_m.fill(0.015);
        this->pistons.head_clearance_height_m.fill(0.0086);
        this->pistons.friction_n_m_s2_per_r2.fill(0.00003);
        this->inlet_cam.ramp_theta_r.fill(248.0 / 1.342 * g_pi_r / 180.0);
        this->outlet_cam.ramp_theta_r.fill(248.0 / 1.342 * g_pi_r / 180.0);
        this->pistons.calc_bank_angles();

        /*
         * in   2 deg BTDC ... 66 deg ABDC   248 deg
         *
         * ex  68 deg BBDC ...  0 deg BTDC   248 deg
         *
         * ramp = 248 / 1.342
         */

        double tdc_r = 0.0;
        for(const size_t i: { 0, 1, 2, 3, 4, 5 })
        {
            this->pistons.theta0_r[i] = tdc_r - this->pistons.bank_angle_r[i];
            this->inlet_cam.engage_theta_r[i]  = tdc_r + g_otto_intake_cycle_r - 2.0 * g_pi_r / 180.0;
            this->sparkplugs.engage_theta_r[i] = tdc_r + g_otto_combustion_cycle_r - 0.38;
            this->outlet_cam.engage_theta_r[i] = tdc_r + g_otto_exhaust_cycle_r - 68.0 * g_pi_r / 180.0;
            tdc_r += g_otto_cycle_r / get_width();
        }
        for(auto& flow: this->flows)
        {
            flow.turbulence_ratio = 0.15;
            flow.chamber_nozzle_open_ratio.fill(1.0);
            flow.chamber_nozzle_flow_area_m2 = {
                0.0012,
                0.0015,
                0.0010,
                0.0036,
            };
            flow.chamber_volume_m3 = { 9999.0, 0.00100, 0.000, 0.00150, 9999.0 };
        }
        this->throttle.mapping.table = { 0.0009, 0.03, 0.12, 1.0 };
        this->throttle.ramp_time_s = 0.05;

        /*
         * ex   0      2      4
         *      |      |      |
         *    |=+======+======+===> 0.88 m
         *
         *      1      3      5
         *      |      |      |
         *    |=+======+======+====> 0.95 m
         */

        exhaust_connects = {{
            { 0, 0.000f, 0.34 },
            { 1, 0.045f, 0.25 },
            { 0, 0.044f, 0.44 },
            { 1, 0.102f, 0.12 },
            { 0, 0.115f, 0.19 },
            { 1, 0.185f, 0.30 }
        }};

        /*
         *             c             3 c
         * L = 0.71   ---- = 142    ---- = 426
         *            4 L            4 L
         *
         * |=+====+====+====+=======+======= throttle
         *                         mic
         *                       2 L / 3
         */

        intake_connects = {{
            { 0, 0.000f, 0.25 },
            { 0, 0.046f, 0.25 },
            { 0, 0.046f, 0.25 },
            { 0, 0.142f, 0.25 },
            { 0, 0.142f, 0.25 },
            { 0, 0.248f, 0.25 }
        }};
        {
            auto& pipe = exhaust_pipes[0];
            pipe.length_m = 0.88f;
            pipe.mic_position_m = 0.85f;
            pipe.mic_gain_ratio = 1.30f;
            pipe.outlet_loss_ratio = 0.20f;
            pipe.min_static_pressure_pa = 30000.0f;
            pipe.max_static_pressure_pa = 370000.0f;
        }
        {
            auto& pipe = exhaust_pipes[1];
            pipe.length_m = 0.95f;
            pipe.mic_position_m = 0.92f;
            pipe.mic_gain_ratio = 1.30f;
            pipe.outlet_loss_ratio = 0.20f;
            pipe.min_static_pressure_pa = 30000.0f;
            pipe.max_static_pressure_pa = 370000.0f;
        }
        {
            auto& pipe = intake_pipes[0];
            pipe.length_m = 0.71f;
            pipe.mic_position_m = 0.47f;
            pipe.mic_gain_ratio = 0.14f;
            pipe.outlet_loss_ratio = 0.10f;
            pipe.min_static_pressure_pa = 10000.0f;
            pipe.max_static_pressure_pa = 370000.0f;
        }
        this->intake_dc.set_cutoff_frequency(8.0);
        this->exhaust_dc.set_cutoff_frequency(8.0);
        this->gain.ratio = 0.0000063;
    }
};

std::unique_ptr<engine_s> new_engine(const type_e type)
{
    std::unique_ptr<engine_s> engine;
    switch(type)
    {
    default:
    case type_e::i4_2000cc:
        engine = std::make_unique<i4_2000cc_s>();
        break;
    case type_e::v6_3700cc:
        engine = std::make_unique<v6_3700cc_s>();
        break;
    }
    engine->reset();
    return engine;
}

}
