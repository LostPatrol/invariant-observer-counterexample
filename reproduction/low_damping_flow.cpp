// Enclose the signed monodromy polynomial for an exact horizontal-field spin.
#define main frozen_interval_program
#include "interval_taylor.cpp"
#undef main

namespace low_damping {

// Orders and dimensions are also checked by the independent rational driver.
constexpr int size = 5;
constexpr int flights = 128;
constexpr int terms = 23;
constexpr int time_order = 32;
using Matrix = array<array<I, size>, size>;
using Bound = array<array<double, size>, size>;
using Poly = array<Matrix, terms>;

// All dyadic endpoints are read from their exact binary64 bit patterns.
I read_interval() {
    const double lower = readbits(), upper = readbits();
    return {lower, upper};
}

bool zero(I x) { return x.l == 0.0 && x.h == 0.0; }

// Avoid roundoff for exact zeros while preserving outward rounding elsewhere.
void add(I& sum, I a) {
    if (!zero(a)) sum = zero(sum) ? a : sum + a;
}

void add_product(I& sum, I a, I b) {
    if (!zero(a) && !zero(b)) add(sum, a*b);
}

void add_positive(double& sum, double a) {
    if (a > 0.0) {
        sum = up(sum+a);
        if (!isfinite(sum)) throw runtime_error("nonfinite propagated radius");
    }
}

double mul_positive(double a, double b) {
    return a == 0.0 || b == 0.0 ? 0.0 : up(a*b);
}

// Absolute entry bounds for interval coefficients and their polynomial on [-1,1].
Bound abs_matrix(const Matrix& m) {
    Bound out{};
    for (int i = 0; i < size; ++i)
        for (int j = 0; j < size; ++j)
            out[i][j] = max(abs(m[i][j].l), abs(m[i][j].h));
    return out;
}

void add_product(Bound& sum, const Bound& a, const Bound& b) {
    for (int i = 0; i < size; ++i)
        for (int j = 0; j < size; ++j)
            for (int k = 0; k < size; ++k)
                add_positive(sum[i][j], mul_positive(a[i][k], b[k][j]));
}

// Compute the truncated local propagator in time and the common parameter.
Poly local_poly(const Matrix& a, const array<I, size>& b, I lambda_center, I lambda_half,
                I clock, I frequency, I cosine, I sine) {
    array<Poly, time_order + 1> x{};
    array<I, time_order> cos_coeff{}, sin_coeff{};
    cos_coeff[0] = cosine;
    sin_coeff[0] = sine;
    for (int n = 1; n < time_order; ++n) {
        cos_coeff[n] = -(frequency*sin_coeff[n-1])/double(n);
        sin_coeff[n] = (frequency*cos_coeff[n-1])/double(n);
    }
    Poly result{};
    for (int i = 0; i < size; ++i) result[0][i][i] = x[0][0][i][i] = I(1);
    for (int n = 0; n < time_order; ++n) {
        const I scale = clock/double(n+1);
        for (int k = 0; k <= min(n+1, terms-1); ++k) {
            for (int l = 0; l < size; ++l) {
                // The magnetic term has rank one and uses only rows zero and one.
                I central, sensitivity;
                for (int j = 0; j <= n; ++j) {
                    add_product(central, cos_coeff[j], x[n-j][k][0][l]);
                    add_product(central, -sin_coeff[j], x[n-j][k][1][l]);
                    if (k > 0) {
                        add_product(sensitivity, cos_coeff[j], x[n-j][k-1][0][l]);
                        add_product(sensitivity, -sin_coeff[j], x[n-j][k-1][1][l]);
                    }
                }
                I rate;
                add_product(rate, lambda_center, central);
                add_product(rate, lambda_half, sensitivity);
                for (int i = 0; i < size; ++i) {
                    I rhs;
                    add_product(rhs, b[i], rate);
                    for (int j = 0; j < size; ++j) add_product(rhs, a[i][j], x[n][k][j][l]);
                    if (!zero(rhs)) x[n+1][k][i][l] = scale*rhs;
                    add(result[k][i][l], x[n+1][k][i][l]);
                }
            }
        }
    }
    return result;
}

// Compose signed polynomial coefficients. Only discarded degrees and analytic tails
// propagate through nonnegative radius bounds.
void advance(Poly& prefix, Bound& error, const Poly& step, double tail) {
    Poly next{};
    array<Bound, terms> step_abs{}, prefix_abs{};
    Bound local_bound{}, prefix_bound{}, tail_matrix{}, new_error{};
    for (int k = 0; k < terms; ++k) {
        step_abs[k] = abs_matrix(step[k]);
        prefix_abs[k] = abs_matrix(prefix[k]);
        for (int i = 0; i < size; ++i)
            for (int j = 0; j < size; ++j) {
                add_positive(local_bound[i][j], step_abs[k][i][j]);
                add_positive(prefix_bound[i][j], prefix_abs[k][i][j]);
            }
    }
    for (int i = 0; i < size; ++i)
        for (int j = 0; j < size; ++j) {
            tail_matrix[i][j] = tail;
            add_positive(local_bound[i][j], tail);
        }
    add_product(new_error, local_bound, error);
    add_product(new_error, tail_matrix, prefix_bound);
    for (int u = 0; u < terms; ++u) {
        for (int v = 0; v < terms; ++v) {
            if (u+v >= terms) {
                add_product(new_error, step_abs[u], prefix_abs[v]);
                continue;
            }
            for (int i = 0; i < size; ++i)
                for (int j = 0; j < size; ++j)
                    for (int k = 0; k < size; ++k)
                        add_product(next[u+v][i][j], step[u][i][k], prefix[v][k][j]);
        }
    }
    prefix = next;
    error = new_error;
}

} // namespace low_damping

// Verify the arithmetic environment and emit the complete monodromy enclosure.
int main() {
    using namespace low_damping;
    if (!numeric_limits<double>::is_iec559 || fegetround() != FE_TONEAREST ||
        FLT_EVAL_METHOD != 0 || nextafter(0.0,1.0)*1.0 == 0.0)
        throw runtime_error("the certificate requires gradual-underflow binary64 arithmetic");
    Matrix a;
    array<I, low_damping::size> b;
    for (auto& row : a) for (auto& value : row) value = read_interval();
    for (auto& value : b) value = read_interval();
    const I lambda_center = read_interval(), lambda_half = read_interval();
    const I clock = read_interval(), frequency = read_interval();
    const I cos_step = read_interval(), sin_step = read_interval();
    const double tail = readbits();
    if (!(tail > 0.0 && isfinite(tail))) throw runtime_error("invalid analytic tail bound");
    Poly prefix{};
    Bound error{};
    for (int i = 0; i < low_damping::size; ++i) prefix[0][i][i] = I(1);
    I cosine(1), sine(0);
    for (int i = 0; i < flights; ++i) {
        advance(prefix, error, local_poly(a,b,lambda_center,lambda_half,clock,frequency,cosine,sine), tail);
        const I next_cosine = cosine*cos_step - sine*sin_step;
        sine = sine*cos_step + cosine*sin_step;
        cosine = next_cosine;
    }
    cout << flights << ' ' << time_order << ' ' << terms << '\n';
    for (const auto& plane : prefix)
        for (const auto& row : plane)
            for (const auto& value : row) cout << bits(value.l) << ' ' << bits(value.h) << ' ';
    cout << '\n';
    for (const auto& row : error) for (double value : row) cout << bits(value) << ' ';
    cout << '\n';
}
