#pragma once

#include <cstddef>
#include <memory>
#include <span>
#include <vector>
#include <tuple>
#include <string_view>

namespace ensim_n {

constexpr size_t g_sample_rate_hz = 48000;

struct engine_s
{
    virtual void run(size_t steps) = 0;
    virtual void reset() = 0;
    virtual const std::vector<float>& consume(const size_t frames) = 0;
    virtual const std::vector<size_t>& get_buffer_size_history() = 0;
    virtual std::string_view get_name() const = 0;
    virtual size_t get_width() const = 0;
    virtual size_t get_height() const = 0;
    virtual size_t get_source_y() const = 0;
    virtual size_t get_sink_y() const = 0;
    virtual size_t get_intake_pipe_count() const = 0;
    virtual size_t get_exhaust_pipe_count() const = 0;
    virtual size_t get_intake_pipe_cells() const = 0;
    virtual size_t get_exhaust_pipe_cells() const = 0;
    virtual float get_intake_pipe_length_m(const size_t pipe) const = 0;
    virtual float get_exhaust_pipe_length_m(const size_t pipe) const = 0;
    virtual float get_intake_pipe_mic_position_m(const size_t pipe) const = 0;
    virtual float get_exhaust_pipe_mic_position_m(const size_t pipe) const = 0;
    virtual float get_intake_pipe_min_static_pressure_pa(const size_t pipe) const = 0;
    virtual float get_exhaust_pipe_min_static_pressure_pa(const size_t pipe) const = 0;
    virtual float get_intake_pipe_max_static_pressure_pa(const size_t pipe) const = 0;
    virtual float get_exhaust_pipe_max_static_pressure_pa(const size_t pipe) const = 0;
    virtual size_t get_piston_y() const = 0;
    virtual size_t get_audio_exhaust_y() const = 0;
    virtual size_t get_throttle_y() const = 0;
    virtual size_t get_bytes() const = 0;
    virtual size_t get_signal_count() const = 0;
    virtual size_t get_max_gear() const = 0;
    virtual std::string_view get_signal_name(const size_t index) const = 0;
    virtual double get_load_angular_velocity_r_per_s() const = 0;
    virtual double get_engine_angular_velocity_r_per_s() const = 0;
    virtual double get_limiter_angular_velocity_r_per_s() const = 0;
    virtual double get_load_max_angular_velocity_r_per_s() const = 0;
    virtual double get_port_flow_area_m2(const size_t x, const size_t y) const = 0;
    virtual double get_port_open_ratio(const size_t x, const size_t y) const = 0;
    virtual double get_chamber_volume_m3(const size_t x, const size_t y) const = 0;
    virtual bool get_panic(const size_t x, const size_t y) const = 0;
    virtual size_t get_gear() const = 0;
    virtual double get_throttle() const = 0;
    virtual double get_throttle_open_ratio() const = 0;
    virtual size_t get_swap_drops() const = 0;
    virtual double get_piston_head_radius_m(const size_t x) const = 0;
    virtual double get_piston_head_height_m(const size_t x) const = 0;
    virtual double get_piston_pin_y_m(const size_t x) const = 0;
    virtual double get_piston_connecting_rod_length_m(const size_t x) const = 0;
    virtual double get_piston_connecting_rod_mass_kg(const size_t x) const = 0;
    virtual double get_piston_crank_diameter_m(const size_t x) const = 0;
    virtual double get_piston_top_dead_center(const size_t x) const = 0;
    virtual double get_piston_pin_phi_r(const size_t x) const = 0;
    virtual double get_piston_bank_angle_r(const size_t x) const = 0;
    virtual double get_piston_crank_theta_r(const size_t x) const = 0;
    virtual float get_exhaust_connect_m(const size_t x) const = 0;
    virtual float get_exhaust_header_length_m(const size_t x) const = 0;
    virtual size_t get_exhaust_connect_pipe(const size_t x) const = 0;
    virtual size_t get_audio_intake_y() const = 0;
    virtual float get_intake_connect_m(const size_t x) const = 0;
    virtual float get_intake_header_length_m(const size_t x) const = 0;
    virtual size_t get_intake_connect_pipe(const size_t x) const = 0;
    virtual double get_crankshaft_mass_kg() const = 0;
    virtual double get_flywheel_mass_kg() const = 0;
    virtual double get_flywheel_radius_m() const = 0;
    virtual double get_flywheel_theta_r() const = 0;
    virtual double get_load_mass_kg() const = 0;
    virtual double get_load_radius_m() const = 0;
    virtual double get_load_theta_r() const = 0;
    virtual bool get_clutch_engaged() const = 0;
    virtual bool get_clutch_disengaged() const = 0; 
    virtual std::tuple<float,float,float> get_room_dimensions_m() const = 0;
    virtual std::tuple<float,float,float> get_mic_position() const = 0;
    virtual std::tuple<float,float,float> get_intake_impulse_position() const = 0;
    virtual std::tuple<float,float,float> get_exhaust_impulse_position() const = 0;
    virtual const std::vector<double>& get_signal(const size_t index) const = 0;
    virtual const std::vector<double>& get_static_temperature_signal_k() const = 0;
    virtual const std::vector<double>& get_static_pressure_signal_pa() const = 0;
    virtual const std::vector<double>& get_volume_signal_m3() const = 0;
    virtual const std::vector<double>& get_engine_inertia_torque_signal_n_m() const = 0;
    virtual const std::vector<float>& get_audio_signal() const = 0;
    virtual const std::vector<float>& get_audio_signal_front() const = 0;
    virtual const std::vector<float>& get_intake_pipe_pressure_signal(const size_t pipe) const = 0;
    virtual const std::vector<float>& get_exhaust_pipe_pressure_signal(const size_t pipe) const = 0;
    virtual const std::vector<float>& get_intake_impulse_signal() const = 0;
    virtual const std::vector<float>& get_exhaust_impulse_signal() const = 0;
    virtual void set_throttle(const double open_ratio) = 0;
    virtual void set_injection_on() = 0;
    virtual void set_injection_off() = 0;
    virtual void increment_gear() = 0;
    virtual void decrement_gear() = 0;
    virtual void engage_clutch() = 0;
    virtual void disengage_clutch() = 0;
    virtual void engage_load_brake() = 0;
    virtual void disengage_load_brake() = 0;
    virtual void set_logger(const size_t x, const size_t y) = 0;
    virtual void set_swap_lock_on() = 0;
    virtual void set_swap_lock_off() = 0;
    virtual void set_slowmo_on() = 0;
    virtual void set_slowmo_off() = 0;

    virtual ~engine_s() = default;
};

enum class type_e : size_t
{
    i4_2000cc,
    v6_3700cc,
};

std::unique_ptr<engine_s> new_engine(const type_e);

}
