// Enclose state, shooting-time, and coefficient sensitivities for the BMR flow.
#define main frozen_interval_program
#include "interval_taylor.cpp"
#undef main
#include <string>

namespace parameter_flow {

// The seven flow coordinates have one constant timescale and ten polynomial coefficients.
constexpr int state_size = 7;
constexpr int coeff_size = 10;
constexpr int channels = 1 + state_size + 1 + coeff_size;
constexpr int time_channel = state_size + 1;

struct Jet {
    array<I, channels> a{};
    explicit Jet(I value = I(0)) { a[0] = value; }
};

// Each jet encloses a value followed by its independent first derivatives.
Jet operator+(const Jet& a, const Jet& b) {
    Jet result;
    for (int j = 0; j < channels; ++j) result.a[j] = a.a[j] + b.a[j];
    return result;
}
Jet operator-(const Jet& a) {
    Jet result;
    for (int j = 0; j < channels; ++j) result.a[j] = -a.a[j];
    return result;
}
Jet operator-(const Jet& a, const Jet& b) { return a + (-b); }
Jet operator*(const Jet& a, const Jet& b) {
    Jet result(a.a[0] * b.a[0]);
    for (int j = 1; j < channels; ++j) {
        result.a[j] = a.a[0] * b.a[j] + a.a[j] * b.a[0];
    }
    return result;
}
Jet operator*(I a, const Jet& b) {
    Jet result;
    for (int j = 0; j < channels; ++j) result.a[j] = a * b.a[j];
    return result;
}
Jet operator/(const Jet& a, double b) {
    Jet result;
    for (int j = 0; j < channels; ++j) result.a[j] = a.a[j] / b;
    return result;
}

using Tube = array<Jet, state_size>;
using Coefficients = array<Jet, coeff_size>;
using TaylorSeries = array<Jet, ORDER + 1>;

// Extract the n-th product coefficient by convolution.
Jet convolution(const TaylorSeries& a, const TaylorSeries& b, int n) {
    Jet result;
    for (int j = 0; j <= n; ++j) result = result + a[j] * b[n-j];
    return result;
}

struct Flow {
    array<TaylorSeries, state_size> values;
    TaylorSeries nx, ny, nz, wx, wy, wz;
    Jet time_scale;
    const Coefficients& param;

    // The physical parameters enter as five damping/stiffness and five yaw coefficients.
    Flow(const Tube& start, const Jet& time, const Coefficients& p)
        : time_scale(time), param(p) {
        for (int j = 0; j < state_size; ++j) values[j][0] = start[j];
    }

    // Evaluate a Taylor coefficient of the scaled polynomial dynamics.
    Tube field(int n) {
        const auto& [w, x, y, z, X, Y, Z] = values;
        const auto& [k1, k2, h1, h2, d, xx, xy, zz, cx, cy] = param;
        const Jet one(I(n == 0 ? 1 : 0));
        const Jet x2 = convolution(x, x, n);
        const Jet y2 = convolution(y, y, n);
        nx[n] = I(2) * (convolution(x, z, n) + convolution(w, y, n));
        ny[n] = I(2) * (convolution(y, z, n) - convolution(w, x, n));
        nz[n] = one - I(2) * (x2 + y2);
        wx[n] = -(k2 * Y[n]);
        wy[n] = k1 * X[n];
        wz[n] = xx * (x2-y2) + xy * convolution(x, y, n)
              + zz * convolution(w, z, n) + cx * nx[n] + cy * ny[n];
        const auto conv = [n](const TaylorSeries& a, const TaylorSeries& b) {
            return convolution(a, b, n);
        };
        Tube rhs{
            I(-0.5) * (conv(wx,x) + conv(wy,y) + conv(wz,z)),
            I(0.5) * (conv(w,wx) + conv(wy,z) - conv(wz,y)),
            I(0.5) * (conv(w,wy) + conv(wz,x) - conv(wx,z)),
            I(0.5) * (conv(w,wz) + conv(wx,y) - conv(wy,x)),
            conv(wy,Z) - conv(wz,Y) - nx[n] - h1 * X[n],
            conv(wz,X) - conv(wx,Z) - ny[n] - h2 * Y[n],
            conv(wx,Y) - conv(wy,X) + one - nz[n] - d * Z[n],
        };
        for (auto& coord : rhs) coord = time_scale * coord;
        return rhs;
    }

    // Advance the coefficient recurrence through the requested order.
    void calculate(int order) {
        for (int n = 0; n < order; ++n) {
            const auto rhs = field(n);
            for (int j = 0; j < state_size; ++j) values[j][n+1] = rhs[j] / double(n+1);
        }
    }
};

// Strict Picard containment verifies a tube for the augmented variational ODE.
Tube picard_cover(const Tube& start, const Jet& time, const Coefficients& p, double step) {
    Tube candidate = start;
    for (auto& var : candidate) for (auto& channel : var.a) channel = inflate(channel);
    constexpr int iteration_limit = 100;
    for (int iter = 0; iter < iteration_limit; ++iter) {
        const Tube rhs = Flow(candidate, time, p).field(0);
        Tube widened = candidate;
        bool contained = true;
        for (int j = 0; j < state_size; ++j) {
            for (int k = 0; k < channels; ++k) {
                const I range = start[j].a[k] + I(0,step) * rhs[j].a[k];
                if (!contains(candidate[j].a[k], range)) {
                    contained = false;
                    widened[j].a[k] = inflate(hull(candidate[j].a[k], range));
                }
            }
        }
        if (contained) return candidate;
        candidate = widened;
    }
    throw runtime_error("parameter Picard enclosure failed");
}

// Binary64 endpoints are exchanged as exact bit patterns.
I read_interval() {
    const double low = readbits(), high = readbits();
    return I(low, high);
}
void write_interval(const I& value) { cout << bits(value.l) << ' ' << bits(value.h) << ' '; }

} // namespace parameter_flow

// Process a shooting mesh with either a common or individual timescale intervals.
int main(int argc, const char* argv[]) {
    using namespace parameter_flow;
    if (!numeric_limits<double>::is_iec559 || fegetround() != FE_TONEAREST
        || FLT_EVAL_METHOD != 0 || nextafter(0.,1.) == 0.) {
        throw runtime_error("unsupported binary64 environment");
    }
    int count;
    if (!(cin >> count) || count <= 0) throw runtime_error("invalid segment count");
    const double h = readbits();
    if (!(h > 0 && isfinite(h))) throw runtime_error("invalid step");
    const bool local_time = argc == 2 && std::string(argv[1]) == "--local-time";
    if (argc != 1 && !local_time) throw runtime_error("unrecognized interval-flow option");
    Jet time(local_time ? I(0) : read_interval());
    time.a[time_channel] = I(1);
    Coefficients coeff;
    for (int j = 0; j < coeff_size; ++j) {
        coeff[j] = Jet(read_interval());
        coeff[j].a[time_channel + 1 + j] = I(1);
    }
    for (int i = 0; i < count; ++i) {
        if (local_time) time.a[0] = read_interval();
        Tube start;
        for (int j = 0; j < state_size; ++j) {
            start[j] = Jet(read_interval());
            start[j].a[j+1] = I(1);
        }
        const Tube cover = picard_cover(start, time, coeff, h);
        Flow integrator(start,time,coeff), remainder(cover,time,coeff);
        const Tube f_start = integrator.field(0), f_cover = remainder.field(0);
        integrator.calculate(ORDER-1);
        remainder.calculate(ORDER);
        for (int j = 0; j < state_size; ++j) {
            for (int k = 0; k < channels; ++k) {
                I end = remainder.values[j][ORDER].a[k];
                for (int n = ORDER-1; n >= 0; --n) end = end * I(h) + integrator.values[j][n].a[k];
                write_interval(end);
            }
            write_interval(cover[j].a[0]);
            write_interval(f_start[j].a[0]);
            write_interval(f_cover[j].a[0]);
        }
        cout << '\n';
    }
    return 0;
}
