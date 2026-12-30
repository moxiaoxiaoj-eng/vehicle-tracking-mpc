#include "mex.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstddef>
#include <limits>

using std::min;
using std::max;

namespace {
using A = mxArray;

constexpr double dt = .001, g = 9.80665, m = 1501., lf = 1.049562958, L = 2.910, lr = L - lf,
                 Iz = 2192.089539, h = .5069120586, radius = .325;
constexpr double Fref[] = {m * g * lr / (2 * L), m * g * lf / (2 * L)};
constexpr double pi = 3.14159265358979323846264338327950288;

void require(bool ok, const char* what) {
    if (!ok)
        mexErrMsgIdAndTxt("rollout:input", "Invalid configuration or data in %s.", what);
}

const A* get(const A* p, const char* name) {
    require(p && mxIsStruct(p) && mxGetNumberOfElements(p) == 1, name);
    const A* a = mxGetField(p, 0, name);
    require(a != nullptr, name);
    return a;
}

const double* numeric(const A* a, mwSize n, const char* name) {
    require(mxIsDouble(a) && !mxIsComplex(a) && !mxIsSparse(a) && mxGetNumberOfElements(a) >= n,
            name);
    return mxGetPr(a);
}

const double* vec(const A* p, const char* name, mwSize n) {
    return numeric(get(p, name), n, name);
}

double val(const A* p, const char* name) {
    const A* a = get(p, name);
    require((mxIsDouble(a) || mxIsLogical(a)) && !mxIsComplex(a) && mxGetNumberOfElements(a) == 1,
            name);
    return mxGetScalar(a);
}

inline double square(double x) {
    return x * x;
}

inline double dot(const double* a, int stride, double p, double y, double rr) {
    return a[0] * p + a[stride] * y + a[2 * stride] * rr + a[3 * stride];
}

inline mwSize segment(const double* knots, mwSize pieces, double& x) {
    if (!(x >= knots[0]))
        x = knots[0];
    x = min(knots[pieces], x);
    const double* it = std::upper_bound(knots + 1, knots + pieces, x);
    return static_cast<mwSize>(it - knots - 1);
}

struct Spline {
    const double *ang, *load, *coeff, *C0;
    mwSize na, nz;

    explicit Spline(const A* prior) {
        const double* dims = vec(prior, "coefficientShape", 4);
        require(dims[0] >= 1 && dims[0] <= 100000 && dims[1] >= 1 && dims[1] <= 10000 &&
                    dims[2] == 4 && dims[3] == 4,
                "spline sizes");
        na = static_cast<mwSize>(dims[0]);
        nz = static_cast<mwSize>(dims[1]);
        ang = vec(prior, "alphaBreaks_rad", na + 1);
        load = vec(prior, "loadBreaks_N", nz + 1);
        C0 = vec(prior, "originC_NperRad", 2);
        coeff = vec(prior, "coefficients", na * nz * 16);
        require(std::is_sorted(ang, ang + na + 1) && std::is_sorted(load, load + nz + 1), "knots");
    }

    inline double evaluate(double x, double z, bool derivative) const {
        const mwSize ia = segment(ang, na, x), iz = segment(load, nz, z);
        const double dx = x - ang[ia], dz = z - load[iz];
        // MATLAB stores the slip interval index first, then the load interval.
        const mwSize page = na * nz, off = ia + na * iz;
        double result = 0;
        for (int j = 0; j < (derivative ? 3 : 4); ++j) {
            double row = 0;
            for (int k = 0; k < 4; ++k)
                row = row * dz + coeff[off + page * (j + 4 * k)];
            result = result * dx + (derivative ? (3 - j) * row : row);
        }
        return result;
    }
};

struct Model {
    Spline spline;
    const double *roll, *geom, *cam, *cn, *relax, *sy, *joint, *longJoint, *mf;
    double compliance, offset, smoothing, decay, gain, maxAlpha, minSpeed;

    explicit Model(const A* M) : spline(get(M, "aligningPrior")) {
        const A *G = get(M, "geometry"), *S = get(M, "steering");
        roll = vec(M, "roll", 2);
        geom = vec(G, "rear", 4);
        cam = vec(G, "camber", 8);
        cn = vec(G, "camber_Knormalized", 2);
        relax = vec(get(M, "lateral"), "responseLength", 2);
        sy = vec(M, "saturation", 6);
        joint = vec(M, "joint", 6);
        longJoint = vec(M, "longJoint", 4);
        mf = vec(M, "longitudinal", 4);
        gain = val(M, "torqueGain");
        compliance = val(S, "compliance_rad_per_N");
        offset = val(S, "signed_force_offset_rad");
        smoothing = val(S, "force_smoothing_N");
        decay = std::exp(-dt / val(S, "tau_s"));
        maxAlpha = val(M, "maxAlphaDeg") * pi / 180.;
        minSpeed = val(M, "minSpeed");
        char kind[32] = {};
        require(mxGetString(get(M, "kinematicMode"), kind, sizeof kind) == 0 &&
                    std::strcmp(kind, "trapezoid") == 0,
                "kinematics");
    }
};

struct Initial {
    double vx, vy, r, phi, ay, ax, drive, pRes, loadRes, vRes, cmd, steer, front, mu, observedMu, K;
    const double *alpha, *omega, *pressure, *C;
    bool cold, ready;

    Initial(const A* s, const Model& T) {
        vx = val(s, "v");
        vy = val(s, "vy");
        r = val(s, "r");
        phi = val(s, "phi");
        ay = val(s, "ay");
        ax = val(s, "ax");
        drive = val(s, "drive");
        pRes = val(s, "p") - (T.roll[0] * phi + T.roll[1] * ay);
        loadRes = val(s, "loadResidual");
        vRes = val(s, "vResidual");
        cmd = val(s, "command");
        steer = val(s, "steer");
        front = val(s, "frontForce");
        alpha = vec(s, "alpha", 2);
        omega = vec(s, "omega", 2);
        pressure = vec(s, "pressure", 2);
        C = vec(s, "predictionC", 2);
        mu = val(s, "predictionMu");
        K = val(s, "predictionK");
        observedMu = val(s, "mu");
        cold = val(s, "coldLinear") != 0;
        ready = val(s, "ready") != 0;
        require(cold || mu > 0, "prediction friction");
    }
};

void rollout(const Model& T, const Initial& s, const double* plan, const double* brake, mwSize n,
             double* Z, A* info, mwSize b, double* Q) {
    double v = s.vx, vy = s.vy, r = s.r, phi = s.phi, ay = s.ay, ax = s.ax, act = s.steer,
           front = s.front, psi = 0, y = 0, alpha[2] = {s.alpha[0], s.alpha[1]},
           om[2] = {s.omega[0], s.omega[1]}, press[2] = {s.pressure[0], s.pressure[1]};
    const double mu = s.mu, K = s.K;
    const double* mf = T.mf;
    const double* sy = T.sy;
    const double* z = T.joint;
    const double* x = T.longJoint;
    double maxAlpha = 0, maxKappa = 0;
    bool finite = true;
    for (mwSize step = 0; step < n; ++step) {
        const double initial = step ? plan[step - 1] : s.cmd;
        double hi[2] = {}, lo[2] = {};
        for (int j = 0; j < 20; ++j) {
            const double t = (20 * step + j + 1) * dt, dec = std::exp(-t / .1);
            // The ramp reaches its target at the start of the next interval.
            const double cmd = initial + (j / 20.) * (plan[step] - initial);
            const double eq =
                cmd - T.compliance * front - T.offset * std::tanh(front / T.smoothing);
            act = eq + (act - eq) * T.decay;
            const double fzr = max(300., (m * g * lf + m * h * ax) / (2 * L) + s.loadRes * dec);
            const double fz[2] = {(m * g - 2 * fzr) / 2, fzr};
            const double pp = T.roll[0] * phi + T.roll[1] * ay + s.pRes * dec;
            const double rear = dot(T.geom, 1, phi, ay, pp);
            const double slip[2] = {act - std::atan2(vy + lf * r + h * pp, v),
                                    rear - std::atan2(vy - lr * r + h * pp, v)};
            double pure[2], align = 0;
            for (int a = 0; a < 2; ++a) {
                hi[a] = j ? max(hi[a], slip[a]) : slip[a];
                lo[a] = j ? min(lo[a], slip[a]) : slip[a];
                maxAlpha = max(maxAlpha, std::abs(slip[a]));
                const double cam = 2 * fz[a] * dot(T.cam + a, 2, phi, ay, pp) * T.cn[a];
                const double e = std::exp(-v * dt / T.relax[a]);
                alpha[a] = e * alpha[a] + (1 - e) * slip[a];
                const double ca = s.C[a] * fz[a] / Fref[a], scale = s.C[a] / T.spline.C0[a];
                if (s.cold) {
                    pure[a] = ca * alpha[a] + cam;
                    align += 2 * T.spline.evaluate(0, fz[a], true) * alpha[a] * scale;
                } else {
                    const double d = 2 * fz[a] * mu * sy[a], c = sy[a + 2],
                                 q = ca / (c * d) * alpha[a];
                    pure[a] = d * std::sin(c * std::atan(q - sy[4 + a] * (q - std::atan(q)))) + cam;
                    align += 2 * mu * T.spline.evaluate(alpha[a] / mu * scale, fz[a], false);
                }
            }
            double fx[2], lz[2], fyr = s.cold ? pure[1] : 0;
            const double center = v + s.vRes * std::exp(-t / .08);
            for (int w = 0; w < 2; ++w) {
                const double vw = center - (w ? -0.75 : 0.75) * r;
                const double kap = (radius * om[w] - vw) / max(vw, 1.);
                maxKappa = max(maxKappa, std::abs(kap));
                const double side = w ? ay : -ay;
                lz[w] = max(300., fzr + side * x[0]);
                if (s.cold)
                    fx[w] = K * mf[1] * lz[w] * kap;
                else {
                    const double wx =
                        std::cos(x[3] * std::atan(x[1] * alpha[1] / mu /
                                                  std::sqrt(1 + square(x[2] * kap / mu))));
                    const double B = K * mf[1] / (mf[0] * mf[2]), zz = B * kap / mu;
                    fx[w] = mu * (mf[0] * lz[w]) *
                            std::sin(mf[2] * std::atan(zz - mf[3] * (zz - std::atan(zz)))) * wx;
                    const double wy =
                        max(0., std::cos(z[3] *
                                         std::atan(z[1] * kap / mu /
                                                   std::sqrt(1 + square(z[2] * alpha[1] / mu)))));
                    const double ly = max(300., fzr + side * z[0]);
                    fyr += pure[1] / 2 * ly / fzr * wy;
                }
            }
            front = pure[0] + s.drive * std::sin(act);
            fyr += (fx[0] + fx[1]) * std::sin(rear);
            const double fsum = front + fyr;
            const double mom =
                lf * front - lr * fyr - align + .75 * (fx[1] - fx[0]) + z[5] * (pure[1] - fyr);
            const double v0 = v, vy0 = vy, r0 = r, psi0 = psi;
            ay = fsum / m;
            ax = (s.drive + (fx[0] + fx[1])) / m;
            v += dt * (ax + vy0 * r0);
            vy += dt * (ay - v0 * r0);
            r += dt * (mom / Iz);
            phi += dt * pp;
            for (int w = 0; w < 2; ++w) {
                press[w] += (brake[step] - press[w]) * dt / .06;
                const double torque = -T.gain * press[w];
                om[w] +=
                    dt * (torque - radius * (fx[w] + lz[w] * (.0038 + .000026 * v * 3.6))) / 1.6;
            }
            psi = psi0 + dt * (r0 + r) / 2;
            y += dt *
                 ((v0 * std::sin(psi0) + vy0 * std::cos(psi0)) +
                  (v * std::sin(psi) + vy * std::cos(psi))) /
                 2;
            finite = finite && std::isfinite(y) && std::isfinite(psi) && std::isfinite(vy) &&
                     std::isfinite(r) && std::isfinite(v);
        }
        // One page per plan, with columns [y, psi, vy, r, v].
        Z[step] = y;
        Z[step + n] = psi;
        Z[step + 2 * n] = vy;
        Z[step + 3 * n] = r;
        Z[step + 4 * n] = v;
        if (Q) {
            Q[step] = hi[0];
            Q[step + n] = hi[1];
            Q[step + 2 * n] = -lo[0];
            Q[step + 3 * n] = -lo[1];
        }
    }
    const bool domain =
        finite && (s.cold || (s.observedMu >= .4 && s.observedMu <= .9 && mu >= .4 && mu <= .9)) &&
        s.vx >= T.minSpeed && s.vx <= 30 && maxAlpha <= T.maxAlpha && maxKappa <= .2;
    mxSetFieldByNumber(info, b, 0, mxCreateLogicalScalar(finite));
    mxSetFieldByNumber(info, b, 1, mxCreateLogicalScalar(domain));
    mxSetFieldByNumber(info, b, 2, mxCreateLogicalScalar(s.ready));
    mxSetFieldByNumber(info, b, 3, mxCreateDoubleScalar(maxAlpha));
    mxSetFieldByNumber(info, b, 4, mxCreateDoubleScalar(maxKappa));
}
}

void mexFunction(int nlhs, mxArray* lhs[], int nrhs, const mxArray* rhs[]) {
    require(nrhs == 4 && (nlhs == 2 || nlhs == 3),
            "usage: [Z,info,Qalpha]=mpc_rollout(state,plans,pressure,model)");
    require(mxGetNumberOfDimensions(rhs[1]) == 2, "plan dimensions");
    const mwSize n = mxGetM(rhs[1]), nb = mxGetN(rhs[1]);
    // One trajectory, or the nominal trajectory plus eight perturbations.
    require(n == 20 && (nb == 1 || nb == 9), "20-step plans");
    const double* plans = numeric(rhs[1], n * nb, "plans");
    const double* press = numeric(rhs[2], n, "pressure plan");
    Model T(rhs[3]);
    Initial s(rhs[0], T);
    mwSize sizes[] = {n, 5, nb};
    lhs[0] = mxCreateNumericArray(3, sizes, mxDOUBLE_CLASS, mxREAL);
    const char* members[] = {"finite", "domainOK", "ready", "maxAlpha", "maxKappa"};
    lhs[1] = mxCreateStructMatrix(1, nb, 5, members);
    double* a = nullptr;
    if (nlhs == 3) {
        sizes[1] = 4;
        lhs[2] = mxCreateNumericArray(3, sizes, mxDOUBLE_CLASS, mxREAL);
        a = mxGetPr(lhs[2]);
    }
    for (mwSize b = 0; b < nb; ++b)
        rollout(T, s, plans + n * b, press, n, mxGetPr(lhs[0]) + 5 * n * b, lhs[1], b,
                a ? a + 4 * n * b : nullptr);
}
