#include "ensim.hh"

#include <algorithm>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <atomic>
#include <mutex>
#include <numeric>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include <raylib.h>
#include <raymath.h>
#include <rlgl.h>

namespace gui_n {

constexpr int g_fps = 60;
constexpr int g_panic_fps = g_fps / 10;
constexpr float g_margin_p = 8.0f;
constexpr size_t g_xres_p = 1920;
constexpr size_t g_yres_p = 1080;
constexpr float g_xmid_p = g_xres_p / 2.0f;
constexpr size_t g_mesh_slices = 10;
constexpr float g_steel_density_kg_per_m3 = 7600.0f;
constexpr float g_font_size = 1.0f;
constexpr Color g_plot_signal_colors[] = { RED, BLUE, GREEN, PURPLE, BROWN, YELLOW };
constexpr float g_grid_step_size = 0.21f;
constexpr float g_rot90_r = 90.0f * DEG2RAD;

struct widget_s
{
    Rectangle rectangle = {};

    void place(const float x_p, const float y_p, const float w_p, const float h_p)
    {
        rectangle.x = x_p;
        rectangle.y = y_p;
        rectangle.width = w_p;
        rectangle.height = h_p;
    }

    virtual void draw() const = 0;
    virtual ~widget_s() = default;
};

template<typename T>
using sample_u = std::function<T()>;

template<typename T>
using signal_u = std::function<const T&(size_t)>;

struct tachometer_s: widget_s
{
    static constexpr float start_r = 3.0f * std::numbers::pi_v<float> / 4.0f;
    static constexpr float sweep_r = 3.0f * std::numbers::pi_v<float> / 2.0f;
    static constexpr float inner_radius_ratio = 0.82f;
    static constexpr float outer_radius_ratio = 0.92f;
    static constexpr float needle_radius_ratio = 0.80f;
    static constexpr float tick_radius_ratio = 0.70f;
    static constexpr float tick_line_width_p = 2.0f;
    static constexpr float needle_thickness = 3.0f;
    static constexpr float gauge_thickness = 5.0f;
    sample_u<float> value = {};
    sample_u<float> max = {};
    size_t ticks = 0;

    tachometer_s(const sample_u<float> value, const sample_u<float> max, const size_t ticks)
        : value(value)
        , max(max)
        , ticks(ticks)
        {
        }

    Vector2 to_polar(const float x, const float y, const float angle_r, const float radius_p) const
    {
        return {
            x + std::cos(angle_r) * radius_p,
            y + std::sin(angle_r) * radius_p,
        };
    }

    void draw() const override
    {
        const float radius_p = rectangle.width / 2.0f;
        const Vector2 mid = {
            rectangle.x + radius_p,
            rectangle.y + radius_p,
        };
        DrawCircle(mid.x, mid.y, radius_p, BLACK);
        DrawCircleLines(mid.x, mid.y, radius_p, WHITE);
        for(size_t i = 0; i <= ticks; i++)
        {
            const float tick = static_cast<float>(i) / ticks;
            const float angle_r = start_r + tick * sweep_r;
            const float inner_radius_p = radius_p * inner_radius_ratio;
            const float outer_radius_p = radius_p * outer_radius_ratio;
            DrawLineEx(
                to_polar(mid.x, mid.y, angle_r, inner_radius_p),
                to_polar(mid.x, mid.y, angle_r, outer_radius_p),
                tick_line_width_p,
                WHITE
            );
            const int tick_value = max() * tick;
            const std::string text = std::to_string(tick_value);
            const float tick_radius_p = radius_p * tick_radius_ratio;
            const Vector2 tick_text = to_polar(mid.x, mid.y, angle_r, tick_radius_p);
            const int width_p = MeasureText(text.c_str(), 1);
            DrawText(
                text.c_str(),
                tick_text.x - width_p / 2.0f,
                tick_text.y - 5.0f,
                g_font_size,
                WHITE
            );
        }
        const float ratio = value() / max();
        const float angle_r = start_r + ratio * sweep_r;
        const float needle_radius_p = radius_p * needle_radius_ratio;
        DrawLineEx(mid, to_polar(mid.x, mid.y, angle_r, needle_radius_p), needle_thickness, RED);
        DrawCircle(mid.x, mid.y, gauge_thickness, WHITE);
    }
};

struct range_s
{
    double xmin = std::numeric_limits<double>::max();
    double xmax = std::numeric_limits<double>::lowest();
    double ymin = std::numeric_limits<double>::max();
    double ymax = std::numeric_limits<double>::lowest();

    bool valid() const
    {
        return xmin <= xmax and ymin <= ymax;
    }
};

template<typename T>
struct plot_s: widget_s
{
    std::string title = {};
    signal_u<T> x = {};
    signal_u<T> y = {};
    size_t samples = {};
    size_t signals = {};
    bool clip_check = false;

    plot_s(const std::string& title, const signal_u<T> x, const signal_u<T> y, const size_t samples, const size_t signals, const bool clip_check)
        : title(title)
        , x(x)
        , y(y)
        , samples(samples)
        , signals(signals)
        , clip_check(clip_check)
        {
        }

    range_s get_range() const
    {
        range_s range = {};
        for(size_t signal = 0; signal < signals; signal++)
        {
            const T& sx = x(signal);
            const T& sy = y(signal);
            for(size_t i = 0; i < sx.size(); i++)
            {
                const double xv = sx[i];
                const double yv = sy[i];
                range.xmin = std::min(range.xmin, xv);
                range.xmax = std::max(range.xmax, xv);
                range.ymin = std::min(range.ymin, yv);
                range.ymax = std::max(range.ymax, yv);
            }
        }
        return range;
    }

    void draw() const override
    {
        const range_s range = get_range();
        if(range.valid())
        {
            const double xrange = range.xmax - range.xmin;
            const double yrange = range.ymax - range.ymin;
            std::vector<Vector2> points = {};
            const double x_p = rectangle.x + g_margin_p;
            const double y_p = rectangle.y + g_margin_p;
            size_t width = 0;
            for(size_t signal = 0; signal < signals; signal++)
            {
                const T& sx = x(signal);
                const T& sy = y(signal);
                const size_t size = sx.size();
                width = samples > size ? size : samples;
                points.resize(width);
                for (size_t at = 0; at < width; at++)
                {
                    const size_t i = width > 1 ? at * (size - 1) / (width - 1) : 0;
                    const double nx_p = xrange > 0.0 ? (sx[i] - range.xmin) / xrange : 0.5;
                    const double ny_p = yrange > 0.0 ? (sy[i] - range.ymin) / yrange : 0.5;
                    const double w_p = -2.0 * g_margin_p + rectangle.width;
                    const double h_p = -2.0 * g_margin_p + rectangle.height;
                    points[at].x = x_p + nx_p * w_p;
                    points[at].y = y_p + (1.0 - ny_p) * h_p;
                }
                DrawLineStrip(points.data(), points.size(), g_plot_signal_colors[signal]);
            }
            const double precision = 6.0;
            const double div = range.ymax / range.ymin;
            std::ostringstream metrics;
            metrics
                << title
                << "\nmax: " << std::fixed << std::setprecision(precision) << range.ymax
                << "\nmin: " << std::fixed << std::setprecision(precision) << range.ymin
                << "\nrng: " << std::fixed << std::setprecision(precision) << range.ymax - range.ymin
                << "\ndiv: " << std::fixed << std::setprecision(precision) << div
                << "\nsamples: " << width;
            const bool clipping = range.ymax >= 1.0 or range.ymin <= -1.0;
            DrawText(metrics.str().data(), x_p, y_p, g_font_size, clip_check and clipping ? RED : WHITE);
        }
    }
};

template <typename T>
concept growable_cn = requires(T self, const size_t i)
{
    self.clear();
    self.push_back(i);
};

template<growable_cn T>
const T& lingen(const size_t size)
{
    static T linear;
    linear.clear();
    for(size_t i = 0; i < size; i++)
    {
        linear.push_back(i);
    }
    return linear;
}

template<typename T>
std::unique_ptr<plot_s<T>> make_plot(
    const std::string& title,
    const signal_u<T> y,
    const size_t samples,
    const size_t signals,
    const bool clip_check)
{
    const auto x = [y](const size_t signal)-> auto& {
        return lingen<T>(y(signal).size());
    };
    return std::make_unique<plot_s<T>>(title, x, y, samples, signals, clip_check);
}

template<typename T>
std::unique_ptr<plot_s<T>> make_plot(
    const std::string& title,
    const signal_u<T> x,
    const signal_u<T> y,
    const size_t samples,
    const size_t signals,
    const bool clip_check)
{
    return std::make_unique<plot_s<T>>(title, x, y, samples, signals, clip_check);
}

struct widgets_s
{
    static constexpr float hud_gauge_width_p = 192.0f;
    static constexpr float sidebar_width_p = g_xres_p / 3;
    static constexpr size_t signal_samples = sidebar_width_p;
    static constexpr size_t tachometer_ticks = 10;
    std::vector<std::unique_ptr<widget_s>> self = {};
    ensim_n::engine_s* engine = {};
    std::map<ensim_n::engine_s*, float> budgets = {};

    auto begin()
    {
        return self.begin();
    }

    const auto begin() const
    {
        return self.begin();
    }

    auto end()
    {
        return self.end();
    }

    const auto end() const
    {
        return self.end();
    }

    float measure_budget(ensim_n::engine_s* engine)
    {
        const size_t samples = ensim_n::g_sample_rate_hz / 10;
        const double t0_s = GetTime();
        engine->run(samples);
        const double t1_s = GetTime();
        return (t1_s - t0_s) * ensim_n::g_sample_rate_hz / samples;
    }

    void set(ensim_n::engine_s* engine)
    {
        this->engine = engine;
        if(not budgets.contains(engine))
        {
            budgets[engine] = measure_budget(engine);
        }
        regen();
    }

    void regen_hud()
    {
        std::unique_ptr<widget_s> engine_angular_velocity = std::make_unique<tachometer_s>(
            [this]()-> auto {
                return engine->get_engine_angular_velocity_r_per_s();
            },
            [this]()-> auto {
                return engine->get_limiter_angular_velocity_r_per_s();
            },
            tachometer_ticks
        );
        std::unique_ptr<widget_s> load_angular_velocity = std::make_unique<tachometer_s>(
            [this]()-> auto {
                return engine->get_load_angular_velocity_r_per_s();
            },
            [this]()-> auto {
                return engine->get_load_max_angular_velocity_r_per_s();
            },
            tachometer_ticks
        );
        std::unique_ptr<widget_s> gear = std::make_unique<tachometer_s>(
            [this]()-> auto {
                return engine->get_gear();
            },
            [this]()-> auto {
                return engine->get_max_gear();
            },
            engine->get_max_gear()
        );
        std::unique_ptr<widget_s> budget = std::make_unique<tachometer_s>(
            [this]()-> auto {
                return 100.0f * budgets.at(engine);
            },
            []()-> auto {
                return 100.0f;
            },
            5
        );
        std::unique_ptr<widget_s> throttle = std::make_unique<tachometer_s>(
            [this]()-> auto {
                return 100.0f * engine->get_throttle_open_ratio();
            },
            []()-> auto {
                return 100.0f;
            },
            5
        );
        const float margin_p = 4.0f * g_margin_p;
        const float w_p = hud_gauge_width_p;
        engine_angular_velocity->place(
            g_xmid_p - margin_p - w_p,
            g_yres_p - w_p,
            w_p,
            w_p
        );
        load_angular_velocity->place(
            g_xmid_p + margin_p,
            g_yres_p - w_p,
            w_p,
            w_p
        );
        const float gear_w_p = hud_gauge_width_p / 1.75f;
        gear->place(
            g_xmid_p - gear_w_p / 2.0f,
            g_yres_p - gear_w_p,
            gear_w_p,
            gear_w_p
        );
        const float budget_w_p = gear_w_p;
        budget->place(
            g_xmid_p - budget_w_p / 2.0f,
            g_yres_p - gear_w_p - budget_w_p - 3.0f * g_margin_p,
            budget_w_p,
            budget_w_p
        );
        self.push_back(std::move(engine_angular_velocity));
        self.push_back(std::move(load_angular_velocity));
        self.push_back(std::move(gear));
        const float throttle_w_p = gear_w_p;
        throttle->place(
            g_xmid_p - margin_p - w_p - g_margin_p - throttle_w_p,
            g_yres_p - throttle_w_p,
            throttle_w_p,
            throttle_w_p
        );
        self.push_back(std::move(budget));
        self.push_back(std::move(throttle));
    }

    void regen_right_sidebar()
    {
        std::vector<std::unique_ptr<widget_s>> right;
        const size_t size = engine->get_signal_count();
        for(size_t i = 0; i < size; i++)
        {
            right.push_back(
                make_plot<std::vector<double>>(
                    std::string(engine->get_signal_name(i)),
                    [this, i](auto)-> auto& {
                        return engine->get_signal(i);
                    },
                    -1,
                    1,
                    false
                )
            );
        }
        float y_p = 0.0f;
        const float x_p = g_xres_p - sidebar_width_p;
        const float h_p = g_yres_p / size;
        for(auto& widget: right)
        {
            widget->place(x_p, y_p, sidebar_width_p, h_p);
            y_p += h_p;
            self.push_back(std::move(widget));
        }
    }

    void regen_left_sidebar()
    {
        std::vector<std::unique_ptr<widget_s>> left;
        left.push_back(
            make_plot<std::vector<float>>(
                "intake pipe pressure (pascals)",
                [this](auto signal)-> auto& {
                    return engine->get_intake_pipe_pressure_signal(signal);
                },
                -1, engine->get_intake_pipe_count(), false
            )
        );
        left.push_back(
            make_plot<std::vector<float>>(
                "exhaust pipe pressure (pascals)",
                [this](auto signal)-> auto& {
                    return engine->get_exhaust_pipe_pressure_signal(signal);
                },
                -1, engine->get_exhaust_pipe_count(), false
            )
        );
        left.push_back(
            make_plot<std::vector<double>>(
                "pressure-volume (pascals-m3) graph",
                [this](auto)-> auto& {
                    return engine->get_volume_signal_m3();
                },
                [this](auto)-> auto& {
                    return engine->get_static_pressure_signal_pa();
                },
                signal_samples, 1, false
            )
        );
        left.push_back(
            make_plot<std::vector<double>>(
                "temperature-volume (kelvin-m3) graph",
                [this](auto)-> auto& {
                    return engine->get_volume_signal_m3();
                },
                [this](auto)-> auto& {
                    return engine->get_static_temperature_signal_k();
                },
                signal_samples, 1, false
            )
        );
        left.push_back(
            make_plot<std::vector<double>>(
                "engine inertia torque (n-m)",
                [this](auto)-> auto& {
                    return engine->get_engine_inertia_torque_signal_n_m();
                },
                signal_samples, 1, false
            )
        );
        left.push_back(
            make_plot<std::vector<float>>(
                "audio signal",
                [this](auto)-> auto& {
                    return engine->get_audio_signal_front();
                },
                -1, 1, true
            )
        );
        left.push_back(
            make_plot<std::vector<size_t>>(
                "producer audio queue size",
                [this](auto)-> auto& {
                    return engine->get_buffer_size_history();
                },
                -1, 1, false
            )
        );
        left.push_back(
            make_plot<std::vector<float>>(
                "room impulse response",
                [this](auto signal)-> auto& {
                    return signal == 0 ? engine->get_intake_impulse_signal() : engine->get_exhaust_impulse_signal();
                },
                -1, 2, false
            )
        );
        float y_p = 0.0f;
        const float x_p = 0.0f;
        const float h_p = g_yres_p / left.size();
        for(auto& widget: left)
        {
            widget->place(x_p, y_p, sidebar_width_p, h_p);
            y_p += h_p;
            self.push_back(std::move(widget));
        }
    }

    void regen()
    {
        self.clear();
        regen_left_sidebar();
        regen_right_sidebar();
        regen_hud();
    }
};

struct figure_s
{
    Model model = {};

    figure_s() = default;
    figure_s(const figure_s&) = delete;
    figure_s& operator=(const figure_s&) = delete;
    figure_s& operator=(figure_s&&) = delete;
    figure_s(figure_s&&) = delete;

    void load(const Mesh& mesh)
    {
        UnloadModel(model);
        model = LoadModelFromMesh(mesh);
    }

    ~figure_s()
    {
        UnloadModel(model);
    }
};

struct shape_s
{
    figure_s figure = {};
    Color color = {};
    Vector3 rotation = {};
    Vector3 position = {};
    float theta_degrees = {};
};

float calc_cylinder_height_m(const float volume_m3, const float radius_m)
{
    return volume_m3 / (std::numbers::pi_v<float> * radius_m * radius_m);
}

float calc_circle_radius_m(const float area_m2)
{
    return std::sqrt(area_m2 / std::numbers::pi_v<float>);
}

void draw_text(const std::string& text, const Vector3 point, const Color color, const Camera3D& camera)
{
    static constexpr int font_size = 10;
    if(Vector3DotProduct(point - camera.position, camera.target - camera.position) <= 0.0f)
    {
        return;
    }
    const Vector2 mid = GetWorldToScreen(point, camera);
    const int width_p = MeasureText(text.c_str(), font_size);
    const int x_p = mid.x - width_p / 2.0f;
    const int y_p = mid.y - font_size / 2.0f;
    DrawRectangle(x_p - 2, y_p - 1, width_p + 4, font_size + 2, BLACK);
    DrawText(text.c_str(), x_p, y_p, font_size, color);
}

struct link_s
{
    static constexpr float radius_m = 0.002f;
    static constexpr int sides = 6;
    Vector3 from = {};
    Vector3 to = {};
    Color color = BLUE;
    std::string label = {};

    void draw() const
    {
        DrawCylinderEx(from, to, radius_m, radius_m, sides, color);
    }

    void draw_label(const Camera3D& camera) const
    {
        draw_text(label, Vector3Lerp(from, to, 0.5f), color, camera);
    }
};

struct part_s
{
    static constexpr Vector3 render_scale = { 1.0f, 1.0f, 1.0f };
    float x = 0.0;
    float z = 0.0;
    int x_id = 0;
    int y_id = 0;
    bool panicking = false;
    size_t panicks = 0;
    Vector3 origin = {};
    std::vector<link_s> connections = {};

    part_s(const float x, const float z)
        : x(x * g_grid_step_size)
        , z(z * g_grid_step_size)
        , x_id(x)
        , y_id(z)
        , origin(this->x, 0, this->z)
        {
        }

    void panic()
    {
        panicking ^= panicks ++ % g_panic_fps == 0;
    }

    static void draw_wire(const shape_s& shape, const Color color)
    {
        static constexpr float depth_bias = 1e-4f;
        const Matrix projection = rlGetMatrixProjection();
        Matrix biased = projection;
        biased.m10 += depth_bias;
        rlSetMatrixProjection(biased);
        DrawModelWiresEx(shape.figure.model, shape.position, shape.rotation, shape.theta_degrees, render_scale, color);
        rlSetMatrixProjection(projection);
    }

    int get_x_id() const { return x_id; }
    int get_y_id() const { return y_id; }
    virtual std::span<const shape_s> get_shapes() const = 0;
    virtual void update() = 0;
    virtual ~part_s() = default;

    virtual void draw_fills() const
    {
        for(const auto& shape: get_shapes())
        {
            DrawModelEx(shape.figure.model, shape.position, shape.rotation, shape.theta_degrees, render_scale, BLACK);
        }
    }

    virtual void draw_wires(const bool selected) const
    {
        for(const auto& shape: get_shapes())
        {
            draw_wire(shape, selected ? BLUE : shape.color);
        }
    }

    void draw_link() const
    {
        for(const auto& connection: connections)
        {
            connection.draw();
        }
    }

    virtual void draw_label(const Camera3D& camera) const
    {
        for(const auto& connection: connections)
        {
            if(not connection.label.empty())
            {
                connection.draw_label(camera);
            }
        }
    }
};

struct port_s: part_s
{
    static constexpr float depth_m = 0.0065f;
    std::array<shape_s, 1> shapes = {};
    float radius_m = 0.0f;
    sample_u<float> get_open_ratio;

    port_s(const float x,
         const float z,
         const float area_m2,
         const sample_u<float> get_open_ratio,
         const std::optional<Vector3> link_to = std::nullopt,
         const Color link_color = BLUE,
         const float header_length_m = 0.0f)
        : part_s(x, z)
        , radius_m(calc_circle_radius_m(area_m2))
        , get_open_ratio(get_open_ratio)
        {
            shapes[0].figure.load(GenMeshCylinder(radius_m, depth_m, g_mesh_slices));
            shapes[0].figure.model.transform = MatrixTranslate(0.0f, -0.5f * depth_m, 0.0f) * MatrixRotateX(g_rot90_r);
            if(link_to)
            {
                const float side = link_to->z < z ? -1.0f : 1.0f;
                connections.push_back({ origin + Vector3(0.0f, radius_m, 0.5f * (g_grid_step_size + side * depth_m)), *link_to, link_color, TextFormat("%.2f m", header_length_m) });
            }
        }

    void update() override
    {
        Vector3 position = origin;
        position.z += g_grid_step_size / 2.0f;
        position.y += radius_m;
        shapes[0].position = position;
        shapes[0].color = ColorLerp(RED, GREEN, get_open_ratio());
    }

    std::span<const shape_s> get_shapes() const override
    {
        return shapes;
    }
};

struct chamber_s: part_s
{
    static constexpr float side_m = 0.085f;
    std::array<shape_s, 1> shapes = {};
    sample_u<bool> get_panic = {};

    chamber_s(
        const float x,
        const float z,
        const float volume_m3,
        const sample_u<bool> get_panic)
        : part_s(x, z)
        , get_panic(get_panic)
        {
            const float height_m = volume_m3 / (side_m * side_m);
            shapes[0].figure.load(GenMeshCube(side_m, height_m, side_m));
            shapes[0].figure.model.transform = MatrixTranslate(0.0f, 0.5f * height_m, 0.0f);
        }

    void update() override
    {
        if(get_panic())
        {
            panic();
        }
        shapes[0].position = origin;
        shapes[0].color = panicking ? RED : WHITE;
    }

    std::span<const shape_s> get_shapes() const override
    {
        return shapes;
    }
};

struct disk_s: part_s
{
    std::array<shape_s, 1> shapes = {};
    sample_u<float> get_theta_r = {};

    disk_s(
        const float x,
        const float z,
        const float mass_kg,
        const float radius_m,
        const sample_u<float> get_theta_r)
        : part_s(x, z)
        , get_theta_r(get_theta_r)
        {
            const float height_m = calc_cylinder_height_m(mass_kg / g_steel_density_kg_per_m3, radius_m);
            shapes[0].figure.load(GenMeshCylinder(radius_m, height_m, g_mesh_slices));
            shapes[0].figure.model.transform = MatrixRotateX(g_rot90_r) * MatrixRotateY(g_rot90_r);
        }

    void update() override
    {
        shapes[0].position = origin;
        shapes[0].rotation = { 1.0f, 0.0f, 0.0f };
        shapes[0].theta_degrees = RAD2DEG * get_theta_r();
        shapes[0].color = WHITE;
    }

    std::span<const shape_s> get_shapes() const override
    {
        return shapes;
    }
};

struct pop_disk_s: disk_s
{
    static constexpr float pop_by_m = 0.05f;
    sample_u<bool> pop = {};

    pop_disk_s(
        const float x,
        const float z,
        const float mass_kg,
        const float radius_m,
        const sample_u<float> get_theta_r,
        const sample_u<bool> pop)
        : disk_s(x, z, mass_kg, radius_m, get_theta_r)
        , pop(pop)
        {
        }

    void update() override
    {
        disk_s::update();
        Vector3 position = origin;
        if(pop())
        {
            position.x -= pop_by_m;
        }
        shapes[0].position = position;
    }
};

/*
 *      +-----+
 *      |  o  |  + throw       | | rod | |
 *      |     |  |             | |     | |
 *  ____|     |____            | |     | |
 * |       +       |           | |       |
 *  \             /  R         | |     | |
 *    \ _______ /              |_|     |_|
 *
 *             pi  2
 * m = 2 t p [ --- R  + 2 w (r + w) ]     r = throw
 *              2
 *           _______________________________
 *          /  2       m
 * R =  _  /  ---- [ ------- - 2 w (r + w) ]
 *       \/    pi     2 t p
 */

struct crank_web_s
{
    static constexpr float thickness_m = 0.023f;
    static constexpr float half_width_m = 0.018f;
    float height_m = 0.0f;
    float radius_m = 0.0f;
    float inner_m = 0.0f;

    crank_web_s(const float mass_kg, const float crank_diameter_m, const float conrod_depth_m)
        : height_m(0.5f * crank_diameter_m + half_width_m)
        , inner_m(0.5f * conrod_depth_m)
        {
            const float area_m2 = mass_kg / (2.0f * thickness_m * g_steel_density_kg_per_m3) - 2.0f * half_width_m * height_m;
            radius_m = std::max(half_width_m, calc_circle_radius_m(2.0f * std::max(area_m2, 0.0f)));
        }

    std::vector<Vector2> calc_outline() const
    {
        std::vector<Vector2> outline = {
            { +half_width_m, 0.0f },
            { +half_width_m, height_m },
            { -half_width_m, height_m },
            { -half_width_m, 0.0f },
        };
        for(size_t i = 0; i <= g_mesh_slices; i++)
        {
            const float theta_r = std::numbers::pi_v<float> * (1.0f + static_cast<float>(i) / g_mesh_slices);
            outline.push_back({ radius_m * cosf(theta_r), radius_m * sinf(theta_r) });
        }
        return outline;
    }

    /*
     *      b1 ----- a1
     *     / |      / |
     *   o1  |    o0  |
     *     \ |      \ |
     *      b0 ----- a0
     *
     *     x0        x1
     */

    Mesh gen_mesh() const
    {
        const std::vector<Vector2> outline = calc_outline();
        std::vector<Vector3> vertices = {};
        for(const float x0: { -inner_m - thickness_m, inner_m })
        for(size_t i = 0; i < outline.size(); i++)
        {
            const float x1 = x0 + thickness_m;
            const Vector2 p = outline[i];
            const Vector2 q = outline[(i + 1) % outline.size()];
            const Vector3 o0 = { x1, 0.0f, 0.0f };
            const Vector3 o1 = { x0, 0.0f, 0.0f };
            const Vector3 a0 = { x1, p.y, p.x };
            const Vector3 a1 = { x1, q.y, q.x };
            const Vector3 b0 = { x0, p.y, p.x };
            const Vector3 b1 = { x0, q.y, q.x };
            vertices.insert(vertices.end(), {
                o0, a1, a0,
                o1, b0, b1,
                a0, a1, b1,
                a0, b1, b0,
            });
        }
        Mesh mesh = {};
        mesh.vertexCount = vertices.size();
        mesh.triangleCount = vertices.size() / 3;
        mesh.vertices = static_cast<float*>(MemAlloc(vertices.size() * sizeof(Vector3)));
        std::copy(vertices.begin(), vertices.end(), reinterpret_cast<Vector3*>(mesh.vertices));
        UploadMesh(&mesh, false);
        return mesh;
    }
};

/*
 *    w
 *  +---+
 *  |   |
 *  |   | l      m = w d l p     w = k d
 *  |   |
 *  +---+ d
 *           _________
 *          /    m
 * d =  _  /  -------
 *       \/    k l p
 */

struct conrod_s
{
    static constexpr float aspect_ratio = 15.0f / 7.0f;
    float height_m = 0.0f;
    float depth_m = 0.0f;
    float width_m = 0.0f;

    conrod_s(const float mass_kg, const float height_m)
        : height_m(height_m)
        , depth_m(std::sqrt(mass_kg / (aspect_ratio * height_m * g_steel_density_kg_per_m3)))
        , width_m(aspect_ratio * depth_m)
        {
        }

    Mesh gen_mesh() const
    {
        return GenMeshCube(width_m, height_m, depth_m);
    }
};

struct piston_s: part_s
{
    float head_height_m = 0.0f;
    conrod_s conrod;
    float bank_angle_r = 0.0f;
    std::array<shape_s, 3> shapes = {};
    sample_u<float> get_pin_y_m = {};
    sample_u<float> get_pin_phi_r = {};
    sample_u<float> get_crank_theta_r = {};
    sample_u<bool> get_panic = {};

    piston_s(
        const float x,
        const float z,
        const float head_radius_m,
        const float head_height_m,
        const float conrod_mass_kg,
        const float conrod_height_m,
        const float crank_diameter_m,
        const float crank_mass_kg,
        const float bank_angle_r,
        const sample_u<float> get_pin_y_m,
        const sample_u<float> get_pin_phi_r,
        const sample_u<float> get_crank_theta_r,
        const sample_u<bool> get_panic)
        : part_s(x, z)
        , head_height_m(head_height_m)
        , conrod(conrod_mass_kg, conrod_height_m)
        , bank_angle_r(bank_angle_r)
        , get_pin_y_m(get_pin_y_m)
        , get_pin_phi_r(get_pin_phi_r)
        , get_crank_theta_r(get_crank_theta_r)
        , get_panic(get_panic)
        {
            shapes[0].figure.load(GenMeshCylinder(head_radius_m, head_height_m, g_mesh_slices));
            shapes[1].figure.load(conrod.gen_mesh());
            shapes[2].figure.load(crank_web_s(crank_mass_kg, crank_diameter_m, conrod.depth_m).gen_mesh());
            shapes[0].figure.model.transform = MatrixRotateY(g_rot90_r);
            shapes[1].figure.model.transform = MatrixRotateY(g_rot90_r) * MatrixTranslate(0.0f, -0.5f * conrod_height_m, 0.0f);
        }

    Vector3 calc_bore_point(const float y_m) const
    {
        return { x, y_m * cosf(bank_angle_r), z + y_m * sinf(bank_angle_r) };
    }

    void update() override
    {
        if(get_panic())
        {
            panic();
        }
        const float pin_y_m = get_pin_y_m();
        shapes[0].position = calc_bore_point(pin_y_m - head_height_m / 2.0f);
        shapes[1].position = calc_bore_point(pin_y_m);
        shapes[2].position = { x, 0.0f, z };
        shapes[0].rotation = { 1.0f, 0.0f, 0.0f };
        shapes[1].rotation = { 1.0f, 0.0f, 0.0f };
        shapes[2].rotation = { 1.0f, 0.0f, 0.0f };
        shapes[0].theta_degrees = RAD2DEG * bank_angle_r;
        shapes[1].theta_degrees = RAD2DEG * (bank_angle_r + get_pin_phi_r());
        shapes[2].theta_degrees = RAD2DEG * get_crank_theta_r();
        shapes[0].color = panicking ? RED : WHITE;
        shapes[1].color = panicking ? RED : WHITE;
        shapes[2].color = panicking ? RED : WHITE;
    }

    std::span<const shape_s> get_shapes() const override
    {
        return shapes;
    }
};

struct pipe_s: part_s
{
    static constexpr float radius_m = 0.025f;
    static constexpr size_t capacity = 1024;
    std::array<shape_s, capacity> shapes = {};
    float y = 0;
    size_t cells = 0;
    signal_u<std::vector<float>> get_pipe_pressure = {};
    float min_pressure_pa = 0.0f;
    float max_pressure_pa = 0.0f;
    float length_m = 0.0f;
    float cell_height_m = 0.0f;

    Vector3 calc_cell_point(const size_t cell, const float h) const
    {
        return origin + Vector3Transform(Vector3(0.0f, h, 0.0f), shapes[cell].figure.model.transform);
    }

    pipe_s(
        const float x,
        const float y,
        const float z,
        const float length_m,
        const float mic_position_m,
        const size_t cells,
        const signal_u<std::vector<float>> get_pipe_pressure,
        const float min_pressure_pa,
        const float max_pressure_pa,
        const Vector3 link_to)
        : part_s(x, z)
        , y(y)
        , cells(cells)
        , get_pipe_pressure(get_pipe_pressure)
        , min_pressure_pa(min_pressure_pa)
        , max_pressure_pa(max_pressure_pa)
        , length_m(length_m)
        , cell_height_m(length_m / cells)
        {
            const float yy = y * g_grid_step_size;
            for(size_t i = 0; i < cells; i++)
            {
                shapes[i].figure.load(GenMeshCylinder(radius_m, cell_height_m, g_mesh_slices));
                shapes[i].figure.model.transform = MatrixRotateZ(g_rot90_r) * MatrixTranslate(i * cell_height_m, yy, 0.0f);
            }
            connections.push_back({ calc_connect_point(mic_position_m), link_to, g_plot_signal_colors[static_cast<size_t>(y)], {} });
        }

    void update() override
    {
        const size_t y_id = y;
        const std::vector<float>& pipe_pressure = get_pipe_pressure(y_id);
        if(pipe_pressure.size() == cells)
        {
            size_t cell = 0;
            for(auto& shape: std::span(shapes).first(cells))
            {
                const float cell_pressure_pa = pipe_pressure[cell];
                const float ratio = (cell_pressure_pa - min_pressure_pa) / (max_pressure_pa - min_pressure_pa);
                const Color color = g_plot_signal_colors[y_id];
                const float clamp = std::clamp(ratio, -1.0f, 1.0f);
                shape.color = ColorLerp(WHITE, color, clamp);
                shape.position = origin;
                cell++;
            }
        }
    }

    std::span<const shape_s> get_shapes() const override
    {
        const std::span<const shape_s> full = shapes;
        const std::span<const shape_s> less = full.first(cells);
        return less;
    }

    void draw_label(const Camera3D& camera) const override
    {
        const std::string text = TextFormat("%.2f m", length_m);
        const Color color = g_plot_signal_colors[static_cast<size_t>(y)];
        draw_text(text, calc_cell_point(cells / 2, 0.5f * cell_height_m), color, camera);
    }

    Vector3 calc_connect_point(const float connect_m) const
    {
        const size_t cell = std::max<size_t>(1, connect_m / length_m * (cells - 1));
        return calc_cell_point(cell, 0.5f * cell_height_m);
    }
};

struct room_s: part_s
{
    static constexpr float sphere_radius_m = 0.05;
    std::array<shape_s, 4> shapes = {};
    std::tuple<float,float,float> mic_position;
    std::tuple<float,float,float> intake_impulse_position;
    std::tuple<float,float,float> exhaust_impulse_position;

    room_s(
        const float x,
        const float z,
        const std::tuple<float,float,float> dimensions,
        const std::tuple<float,float,float> mic_position,
        const std::tuple<float,float,float> intake_impulse_position,
        const std::tuple<float,float,float> exhaust_impulse_position)
        : part_s(x, z)
        , mic_position(mic_position)
        , intake_impulse_position(intake_impulse_position)
        , exhaust_impulse_position(exhaust_impulse_position)
        {
            {
                const auto [width_m, height_m, length_m] = dimensions;
                shapes[0].figure.load(GenMeshCube(width_m, height_m, length_m));
                shapes[0].figure.model.transform = MatrixTranslate(0.5 * width_m, 0.5 * height_m, 0.5 * length_m);
            }{
                shapes[1].figure.load(GenMeshSphere(sphere_radius_m, g_mesh_slices, g_mesh_slices));
            }{
                shapes[2].figure.load(GenMeshSphere(sphere_radius_m, g_mesh_slices, g_mesh_slices));
            }{
                shapes[3].figure.load(GenMeshSphere(sphere_radius_m, g_mesh_slices, g_mesh_slices));
            }
        }

    void draw_fills() const override
    {
    }

    void update() override
    {
        {
            shapes[0].position = origin;
            shapes[0].color = YELLOW;
        }{
            const auto [x_m, y_m, z_m] = mic_position;
            shapes[1].position = origin + Vector3(x_m, y_m, z_m);
            shapes[1].color = RED;
        }{
            shapes[2].position = calc_intake_impulse_point();
            shapes[2].color = BLUE;
        }{
            shapes[3].position = calc_exhaust_impulse_point();
            shapes[3].color = BLUE;
        }
    }

    std::span<const shape_s> get_shapes() const override
    {
        return shapes;
    }

    Vector3 calc_intake_impulse_point() const
    {
        const auto [x_m, y_m, z_m] = intake_impulse_position;
        return origin + Vector3(x_m, y_m, z_m);
    }

    Vector3 calc_exhaust_impulse_point() const
    {
        const auto [x_m, y_m, z_m] = exhaust_impulse_position;
        return origin + Vector3(x_m, y_m, z_m);
    }
};

struct parts_s
{
    std::vector<std::unique_ptr<part_s>> self = {};
    ensim_n::engine_s* engine = nullptr;

    auto begin()
    {
        return self.begin();
    }

    const auto begin() const
    {
        return self.begin();
    }

    auto end()
    {
        return self.end();
    }

    const auto end() const
    {
        return self.end();
    }

    void set(ensim_n::engine_s* engine)
    {
        self.clear();
        this->engine = engine;
        const size_t w = engine->get_width();
        const size_t h = engine->get_height();
        const size_t audio_intake_y = engine->get_audio_intake_y();
        const size_t audio_exhaust_y = engine->get_audio_exhaust_y();
        const float intake_pipe_z = -1.0f;
        const float exhaust_pipe_z = h;
        const float room_z = h + 2;

        auto room_part = std::make_unique<room_s>(
            0,
            room_z,
            engine->get_room_dimensions_m(),
            engine->get_mic_position(),
            engine->get_intake_impulse_position(),
            engine->get_exhaust_impulse_position()
        );
        std::vector<const pipe_s*> intake_pipes = {};
        for(size_t y = 0; y < engine->get_intake_pipe_count(); y++)
        {
            auto pipe_part = std::make_unique<pipe_s>(
                0.0f,
                y,
                intake_pipe_z,
                engine->get_intake_pipe_length_m(y),
                engine->get_intake_pipe_mic_position_m(y),
                engine->get_intake_pipe_cells(),
                [this](auto signal)-> const std::vector<float>& {
                    return this->engine->get_intake_pipe_pressure_signal(signal);
                },
                engine->get_intake_pipe_min_static_pressure_pa(y),
                engine->get_intake_pipe_max_static_pressure_pa(y),
                room_part->calc_intake_impulse_point()
             );
            intake_pipes.push_back(pipe_part.get());
            self.push_back(std::move(pipe_part));
        }
        std::vector<const pipe_s*> exhaust_pipes = {};
        for(size_t y = 0; y < engine->get_exhaust_pipe_count(); y++)
        {
            auto pipe_part = std::make_unique<pipe_s>(
                0.0f,
                y,
                exhaust_pipe_z,
                engine->get_exhaust_pipe_length_m(y),
                engine->get_exhaust_pipe_mic_position_m(y),
                engine->get_exhaust_pipe_cells(),
                [this](auto signal)-> const std::vector<float>& {
                    return this->engine->get_exhaust_pipe_pressure_signal(signal);
                },
                engine->get_exhaust_pipe_min_static_pressure_pa(y),
                engine->get_exhaust_pipe_max_static_pressure_pa(y),
                room_part->calc_exhaust_impulse_point()
             );
            exhaust_pipes.push_back(pipe_part.get());
            self.push_back(std::move(pipe_part));
        }
        self.push_back(std::move(room_part));
        for(size_t x = 0; x < w; x++)
        for(size_t y = 0; y < h; y++)
        {
            const float xx = x;
            const float zz = y;
            const size_t connect_pipe = y == audio_intake_y ? engine->get_intake_connect_pipe(x) : engine->get_exhaust_connect_pipe(x);
            std::optional<Vector3> connect_point = std::nullopt;
            if(y == audio_intake_y)
            {
                connect_point = intake_pipes[connect_pipe]->calc_connect_point(engine->get_intake_connect_m(x));
            }
            if(y == audio_exhaust_y)
            {
                connect_point = exhaust_pipes[connect_pipe]->calc_connect_point(engine->get_exhaust_connect_m(x));
            }
            if(y == engine->get_source_y() or y == engine->get_sink_y())
            {
            }
            else
            if(y == engine->get_piston_y())
            {
                self.push_back(std::make_unique<piston_s>(
                    xx,
                    zz,
                    engine->get_piston_head_radius_m(x),
                    engine->get_piston_head_height_m(x),
                    engine->get_piston_connecting_rod_mass_kg(x),
                    engine->get_piston_connecting_rod_length_m(x),
                    engine->get_piston_crank_diameter_m(x),
                    engine->get_crankshaft_mass_kg() / w,
                    engine->get_piston_bank_angle_r(x),
                    [this, x]()-> auto {
                        return this->engine->get_piston_pin_y_m(x);
                    },
                    [this, x]()-> auto {
                        return this->engine->get_piston_pin_phi_r(x);
                    },
                    [this, x]()-> auto {
                        return this->engine->get_piston_crank_theta_r(x);
                    },
                    [this, x, y]()-> auto {
                        return this->engine->get_panic(x, y);
                    }));
            }
            else
            {
                self.push_back(std::make_unique<chamber_s>(
                    xx,
                    zz,
                    engine->get_chamber_volume_m3(x, y),
                    [this, x, y]()-> auto {
                        return this->engine->get_panic(x, y);
                    }));
            }
            self.push_back(std::make_unique<port_s>(
                xx,
                zz,
                engine->get_port_flow_area_m2(x, y),
                [this, x, y]()-> auto {
                    return this->engine->get_port_open_ratio(x, y);
                },
                connect_point,
                g_plot_signal_colors[connect_pipe],
                y == audio_intake_y ? engine->get_intake_header_length_m(x) : engine->get_exhaust_header_length_m(x)));
        }
        const float flywheel_x = w;
        const float flywheel_z = engine->get_piston_y();
        const float load_x = flywheel_x + 1;
        const float load_z = flywheel_z;
        self.push_back(std::make_unique<pop_disk_s>(
            flywheel_x,
            flywheel_z,
            engine->get_flywheel_mass_kg(),
            engine->get_flywheel_radius_m(),
            [this]()-> auto {
                return this->engine->get_flywheel_theta_r();
            },
            [this]()-> auto {
                return this->engine->get_clutch_disengaged();
            }));
        self.push_back(std::make_unique<disk_s>(
            load_x,
            load_z,
            engine->get_load_mass_kg(),
            engine->get_load_radius_m(),
            [this]()-> auto {
                return this->engine->get_load_theta_r();
            }));
    }

    void update()
    {
        for(const auto& part: self)
        {
            part->update();
        }
    }
};

struct look_s
{
    static constexpr float max_pitch_r = std::numbers::pi_v<float> / 2.1f;
    static constexpr float min_pitch_r = 0.0f;
    static constexpr float min_distance = 0.1f;
    float yaw_r = std::numbers::pi_v<float> / 4.0f;
    float pitch_r = atan(sqrt(0.5f));
    float x = 0.0f;
    float y = 0.0f;
    float distance = 2.0f;

    Camera3D camera = {
        .position = {},
        .target = {},
        .up = { 0.0f, 1.0f, 0.0f },
        .fovy = 45.0f,
        .projection = CAMERA_PERSPECTIVE,
    };

    void update()
    {
        pitch_r = std::clamp(pitch_r, min_pitch_r, max_pitch_r);
        distance = std::max(distance, min_distance);
        const float xx = x * g_grid_step_size;
        const float yy = 0.0f;
        const float zz = y * g_grid_step_size;
        camera.target.x = xx;
        camera.target.y = yy;
        camera.target.z = zz;
        camera.position.x = xx + distance * sinf(yaw_r) * cosf(pitch_r);
        camera.position.y = yy + distance * sinf(pitch_r);
        camera.position.z = zz + distance * cosf(yaw_r) * cosf(pitch_r);
    }
};

using engines_u = std::span<const std::unique_ptr<ensim_n::engine_s>>;

struct audio_s
{
    static constexpr int bit_depth = 32;
    static constexpr int channels = 1;
    static constexpr size_t buffer_size = 4096;
    static inline std::atomic<ensim_n::engine_s*> engine = nullptr;
    AudioStream stream = {};

    static void callback(void* const data, const unsigned frames)
    {
        float* const buffer = static_cast<float*>(data);
        ensim_n::engine_s* const selected = engine;
        if(selected)
        {
            const std::vector<float>& block = selected->consume(frames);
            std::copy(block.begin(), block.end(), buffer);
        }
        else
        {
            std::fill_n(buffer, frames, 0.0f);
        }
    }

    audio_s()
    {
        InitAudioDevice();
        SetAudioStreamBufferSizeDefault(buffer_size);
        stream = LoadAudioStream(ensim_n::g_sample_rate_hz, bit_depth, channels);
        SetAudioStreamCallback(stream, callback);
        PlayAudioStream(stream);
    }

    ~audio_s()
    {
        UnloadAudioStream(stream);
        CloseAudioDevice();
    }
};

struct window_s
{
    static constexpr float grid_steps = 60.0f;
    static constexpr const char* name = "ensim5";
    static constexpr int name_font_size = 20;
    ensim_n::engine_s* engine = {};
    look_s look = {};
    float throttle_ratio = 0.0f;
    size_t selected = 0;

    window_s()
    {
        SetConfigFlags(FLAG_VSYNC_HINT | FLAG_FULLSCREEN_MODE);
        InitWindow(g_xres_p, g_yres_p, name);
        SetTargetFPS(g_fps);
        HideCursor();
        SetTraceLogLevel(LOG_WARNING);
    }

    ~window_s()
    {
        CloseWindow();
    }

    void draw(const widgets_s& widgets)
    {
        for(const auto& widget: widgets)
        {
            widget->draw();
        }
    }

    void draw(const part_s& part)
    {
        const bool selected = part.get_x_id() == look.x and part.get_y_id() == look.y;
        part.draw_fills();
        part.draw_wires(selected);
    }

    void draw(const parts_s& parts)
    {
        BeginMode3D(look.camera);
#if 0
        DrawGrid(grid_steps, g_grid_step_size);
#endif
        for(const auto& part: parts)
        {
            draw(*part.get());
        }
        for(const auto& part: parts)
        {
            part->draw_link();
        }
        EndMode3D();
        for(const auto& part: parts)
        {
            part->draw_label(look.camera);
        }
    }

    void draw_name()
    {
        const std::string name(engine->get_name());
        const int width_p = MeasureText(name.c_str(), name_font_size);
        DrawText(name.c_str(), g_xmid_p - width_p / 2.0f, g_margin_p, name_font_size, WHITE);
    }

    void draw(const widgets_s& widgets, parts_s& parts)
    {
        BeginDrawing();
        ClearBackground(BLACK);
        engine->set_swap_lock_on();
        handle_part_updates(parts);
        draw(parts);
        draw(widgets);
        draw_name();
        engine->set_swap_lock_off();
        EndDrawing();
    }

    void handle_input()
    {
        if(IsKeyPressed(KEY_ZERO))
        {
            engine->set_throttle(throttle_ratio = 0.00f);
            engine->set_injection_off();
        }
        if(IsKeyPressed(KEY_ONE))
        {
            engine->set_throttle(throttle_ratio = 0.00f);
            engine->set_injection_on();
        }
        if(IsKeyPressed(KEY_TWO))
        {
            engine->set_throttle(throttle_ratio = 0.33f);
            engine->set_injection_on();
        }
        if(IsKeyPressed(KEY_THREE))
        {
            engine->set_throttle(throttle_ratio = 0.66f);
            engine->set_injection_on();
        }
        if(IsKeyPressed(KEY_FOUR))
        {
            engine->set_throttle(throttle_ratio = 0.99f);
            engine->set_injection_on();
        }
        if(IsKeyPressed(KEY_PERIOD))
        {
            engine->set_injection_off();
            engine->set_throttle(0.0f);
            engine->disengage_clutch();
            engine->increment_gear();
        }
        if(IsKeyReleased(KEY_PERIOD))
        {
            engine->set_injection_on();
            engine->set_throttle(throttle_ratio);
            engine->engage_clutch();
        }
        if(IsKeyPressed(KEY_COMMA))
        {
            engine->set_throttle(0.99f);
            engine->disengage_clutch();
            engine->decrement_gear();
        }
        if(IsKeyReleased(KEY_COMMA))
        {
            engine->set_throttle(throttle_ratio);
            engine->engage_clutch();
        }
        if(IsKeyPressed(KEY_SPACE))
        {
            engine->engage_load_brake();
        }
        if(IsKeyReleased(KEY_SPACE))
        {
            engine->disengage_load_brake();
        }
        if(IsKeyPressed(KEY_R))
        {
            engine->set_slowmo_on();
        }
        if(IsKeyReleased(KEY_R))
        {
            engine->set_slowmo_off();
        }
        if(IsKeyDown(KEY_Q)) look.distance += 0.05f;
        if(IsKeyDown(KEY_E)) look.distance -= 0.05f;
        if(IsKeyDown(KEY_H)) look.yaw_r -= 0.1f;
        if(IsKeyDown(KEY_L)) look.yaw_r += 0.1f;
        if(IsKeyDown(KEY_J)) look.pitch_r -= 0.1f;
        if(IsKeyDown(KEY_K)) look.pitch_r += 0.1f;
        int dx = 0;
        int dy = 0;
        if(IsKeyPressed(KEY_W)) dy = -1;
        if(IsKeyPressed(KEY_S)) dy = +1;
        if(IsKeyPressed(KEY_A)) dx = -1;
        if(IsKeyPressed(KEY_D)) dx = +1;
        const int dirs = 4;
        const int dir = std::round(look.yaw_r / (std::numbers::pi_v<float> / 2.0f));
        const int id = ((dir % dirs) + dirs) % dirs;
        int mx = 0;
        int my = 0;
        switch(id)
        {
        case 0: mx =  dx; my = +dy; break;
        case 1: mx =  dy; my = -dx; break;
        case 2: mx = -dx; my = -dy; break;
        case 3: mx = -dy; my = +dx; break;
        }
        look.x += mx;
        look.y += my;
    }

    void handle_look()
    {
        look.update();
        engine->set_logger(look.x, look.y);
    }

    void handle_part_updates(parts_s& parts)
    {
        parts.update();
    }

    void handle_select(widgets_s& widgets, parts_s& parts, const engines_u engines)
    {
        const bool held = IsKeyDown(KEY_PERIOD) or IsKeyDown(KEY_COMMA) or IsKeyDown(KEY_SPACE) or IsKeyDown(KEY_R);
        const int step = IsKeyPressed(KEY_RIGHT) - IsKeyPressed(KEY_LEFT);
        if(step != 0 and not held)
        {
            selected = (selected + engines.size() + step) % engines.size();
            set(widgets, parts, engines[selected].get());
        }
    }

    void loop(widgets_s& widgets, parts_s& parts, const engines_u engines)
    {
        set(widgets, parts, engines[selected].get());
        while(not done())
        {
            handle_input();
            handle_select(widgets, parts, engines);
            handle_look();
            draw(widgets, parts);
        }
    }

    void set(widgets_s& widgets, parts_s& parts, ensim_n::engine_s* other)
    {
        engine = other;
        throttle_ratio = engine->get_throttle();
        look.x = engine->get_width() - 1;
        look.y = engine->get_piston_y();
        widgets.set(engine);
        parts.set(engine);
        audio_s::engine = engine;
    }

    bool done()
    {
        return WindowShouldClose();
    }
};
}

int main(int argc, char**)
{
    if(argc == 2)
    {
        auto engine = ensim_n::new_engine(ensim_n::type_e::i4_2000cc);
        engine->run(ensim_n::g_sample_rate_hz);
    }
    else
    {
        const std::unique_ptr<ensim_n::engine_s> engines[] = {
            ensim_n::new_engine(ensim_n::type_e::i4_2000cc),
            ensim_n::new_engine(ensim_n::type_e::v6_3700cc),
        };
        gui_n::window_s window;
        gui_n::widgets_s widgets;
        gui_n::audio_s audio;
        gui_n::parts_s parts;
        window.loop(widgets, parts, engines);
    }
}
