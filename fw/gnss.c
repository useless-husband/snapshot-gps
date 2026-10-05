/* Orbit, coordinates, atmosphere and coarse-time navigation for the
 * firmware.  Each function is a port of the Rust function named in its
 * comment; read them side by side. */
#include "gnss.h"

#include "fmath.h"

#define C_LIGHT 299792458.0
#define MU 3.986005e14
#define OMEGA_E 7.2921151467e-5
#define F_REL -4.442807633e-10
#define GPS_PI 3.1415926535898
#define WGS84_A 6378137.0
#define WGS84_F (1.0 / 298.257223563)
#define WEEK_S 604800.0
#define MS 1e-3

unsigned long ctn_sat_geom_calls;

static vec3 sub(vec3 a, vec3 b)
{
    vec3 r = {{a.v[0] - b.v[0], a.v[1] - b.v[1], a.v[2] - b.v[2]}};
    return r;
}

static double dot(const double *a, const double *b)
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static double norm(vec3 a)
{
    return f_sqrt(dot(a.v, a.v));
}

/* consts::wrap_week */
static double wrap_week(double dt)
{
    if (dt > WEEK_S / 2.0)
        return dt - WEEK_S;
    if (dt < -WEEK_S / 2.0)
        return dt + WEEK_S;
    return dt;
}

/* Ephemeris::position_velocity (the velocity only when vel is not null) */
void sat_position(const struct eph *e, double t, vec3 *pos, vec3 *vel, double *ecc_anomaly)
{
    double a = e->sqrt_a * e->sqrt_a;
    double n0 = f_sqrt(MU / (a * a * a));
    double tk = wrap_week(t - e->toe);
    double n = n0 + e->dn;
    double mk = e->m0 + n * tk;
    double ek = mk, se, ce;
    for (int i = 0; i < 30; i++) {
        f_sincos(ek, &se, &ce);
        double d = (ek - e->e * se - mk) / (1.0 - e->e * ce);
        ek -= d;
        if (f_fabs(d) < 1e-14)
            break;
    }
    f_sincos(ek, &se, &ce);
    double sq = f_sqrt(1.0 - e->e * e->e);
    double nu = f_atan2(sq * se, ce - e->e);
    double phi = nu + e->omega;
    double s2, c2;
    f_sincos(2.0 * phi, &s2, &c2);
    double du = e->cus * s2 + e->cuc * c2;
    double dr = e->crs * s2 + e->crc * c2;
    double di = e->cis * s2 + e->cic * c2;
    double u = phi + du;
    double r = a * (1.0 - e->e * ce) + dr;
    double inc = e->i0 + di + e->idot * tk;
    double su, cu;
    f_sincos(u, &su, &cu);
    double xp = r * cu, yp = r * su;
    double om = e->omega0 + (e->omega_dot - OMEGA_E) * tk - OMEGA_E * e->toe;
    double so, co, si, ci;
    f_sincos(om, &so, &co);
    f_sincos(inc, &si, &ci);
    pos->v[0] = xp * co - yp * ci * so;
    pos->v[1] = xp * so + yp * ci * co;
    pos->v[2] = yp * si;
    *ecc_anomaly = ek;
    if (vel) {
        double one_e = 1.0 - e->e * ce;
        double ek_dot = n / one_e;
        double nu_dot = ek_dot * sq / one_e;
        double u_dot = nu_dot * (1.0 + 2.0 * (e->cus * c2 - e->cuc * s2));
        double r_dot = a * e->e * se * ek_dot + 2.0 * nu_dot * (e->crs * c2 - e->crc * s2);
        double i_dot = e->idot + 2.0 * nu_dot * (e->cis * c2 - e->cic * s2);
        double om_dot = e->omega_dot - OMEGA_E;
        double xp_dot = r_dot * cu - r * u_dot * su;
        double yp_dot = r_dot * su + r * u_dot * cu;
        vel->v[0] = xp_dot * co - yp_dot * ci * so + yp * si * so * i_dot - pos->v[1] * om_dot;
        vel->v[1] = xp_dot * so + yp_dot * ci * co - yp * si * co * i_dot + pos->v[0] * om_dot;
        vel->v[2] = yp_dot * si + yp * ci * i_dot;
    }
}

/* pvt::earth_rotation */
static vec3 earth_rotation(vec3 s, double tau)
{
    double sa, ca;
    f_sincos(OMEGA_E * tau, &sa, &ca);
    vec3 r = {{ca * s.v[0] + sa * s.v[1], -sa * s.v[0] + ca * s.v[1], s.v[2]}};
    return r;
}

/* coords::ecef_to_geodetic */
geodetic ecef_to_geodetic(vec3 r)
{
    double x = r.v[0], y = r.v[1], z = r.v[2];
    double e2 = WGS84_F * (2.0 - WGS84_F);
    double p = f_sqrt(x * x + y * y);
    double lon = f_atan2(y, x);
    double lat = f_atan2(z, p * (1.0 - e2));
    double h = 0.0;
    for (int i = 0; i < 10; i++) {
        double s, c;
        f_sincos(lat, &s, &c);
        double n = WGS84_A / f_sqrt(1.0 - e2 * s * s);
        h = p * c + (z + e2 * n * s) * s - n;
        double new_lat = f_atan2(z, p * (1.0 - e2 * n / (n + h)));
        int done = f_fabs(new_lat - lat) < 1e-14;
        lat = new_lat;
        if (done)
            break;
    }
    geodetic g = {lat, lon, h};
    return g;
}

/* ctn::RxFrame::new (enu rows as coords::enu_matrix) */
void rx_frame_init(struct rx_frame *f, vec3 p)
{
    f->p = p;
    f->geo = ecef_to_geodetic(p);
    double sl, cl, so, co;
    f_sincos(f->geo.lat, &sl, &cl);
    f_sincos(f->geo.lon, &so, &co);
    double m[3][3] = {{-so, co, 0.0}, {-sl * co, -sl * so, cl}, {cl * co, cl * so, sl}};
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            f->enu[i][j] = m[i][j];
    f->near_ground = norm(p) > 6.0e6;
}

/* atmos::klobuchar */
static double klobuchar(const struct ctn_cfg *cfg, geodetic rx, double az, double el, double t)
{
    double phi_u = rx.lat / GPS_PI;
    double lam_u = rx.lon / GPS_PI;
    double e = el / GPS_PI;
    double psi = 0.0137 / (e + 0.11) - 0.022;
    double phi_i = phi_u + psi * f_cos(az);
    if (phi_i < -0.416)
        phi_i = -0.416;
    if (phi_i > 0.416)
        phi_i = 0.416;
    double lam_i = lam_u + psi * f_sin(az) / f_cos(phi_i * GPS_PI);
    double phi_m = phi_i + 0.064 * f_cos((lam_i - 1.617) * GPS_PI);
    double tl = 4.32e4 * lam_i + t;
    tl = f_rem_euclid(tl, 86400.0);
    double q = 0.53 - e;
    double f = 1.0 + 16.0 * (q * q * q);
    const double *b = cfg->beta, *al = cfg->alpha;
    double per = b[0] + phi_m * (b[1] + phi_m * (b[2] + phi_m * b[3]));
    if (per < 72000.0)
        per = 72000.0;
    double amp = al[0] + phi_m * (al[1] + phi_m * (al[2] + phi_m * al[3]));
    if (amp < 0.0)
        amp = 0.0;
    double x = 2.0 * GPS_PI * (tl - 50400.0) / per;
    double delay;
    if (f_fabs(x) < 1.57) {
        double x2 = x * x;
        delay = f * (5e-9 + amp * (1.0 - x * x / 2.0 + x2 * x2 / 24.0));
    } else {
        delay = f * 5e-9;
    }
    return delay * C_LIGHT;
}

/* ctn::tropo_simple */
static double tropo_simple(double el)
{
    return el <= 0.0 ? 0.0 : 2.47 / (f_sin(el) + 0.0121);
}

/* ctn::sat_geom */
void sat_geom(const struct eph *e, const struct rx_frame *rx, double t, const struct ctn_cfg *cfg,
              struct sat_geom *g)
{
    const double tau0 = 0.075;
    ctn_sat_geom_calls++;
    vec3 p = rx->p, sat = {{0, 0, 0}}, st, vel;
    double ecc;
    sat_position(e, t - tau0, &st, &vel, &ecc);
    double tau = tau0;
    for (int i = 0; i < 3; i++) {
        double dtau = tau - tau0;
        vec3 pos = {{st.v[0] - vel.v[0] * dtau, st.v[1] - vel.v[1] * dtau, st.v[2] - vel.v[2] * dtau}};
        sat = earth_rotation(pos, tau);
        tau = norm(sub(sat, p)) / C_LIGHT;
    }
    vec3 d = sub(sat, p);
    double range = norm(d);
    vec3 los = {{d.v[0] / range, d.v[1] / range, d.v[2] / range}};
    double ee = dot(rx->enu[0], d.v), nn = dot(rx->enu[1], d.v), uu = dot(rx->enu[2], d.v);
    double az = f_atan2(ee, nn);
    if (az < 0.0)
        az += 2.0 * 0x1.921fb54442d18p+1;
    double el = f_atan2(uu, f_sqrt(ee * ee + nn * nn));
    double atm = 0.0;
    if (rx->near_ground) {
        if (cfg->has_iono)
            atm += klobuchar(cfg, rx->geo, az, el, t);
        if (cfg->tropo)
            atm += tropo_simple(el);
    }
    double t_tx = t - (range + atm) / C_LIGHT;
    double dtc = wrap_week(t_tx - e->toc);
    double clk = e->af0 + e->af1 * dtc + e->af2 * dtc * dtc + F_REL * e->e * e->sqrt_a * f_sin(ecc) - e->tgd;
    g->t_sv = t_tx + clk;
    g->los = los;
    g->range = range;
    g->range_rate = vel.v[0] * los.v[0] + vel.v[1] * los.v[1] + vel.v[2] * los.v[2];
    g->atm = atm;
    g->clk = clk;
    g->el = el;
    g->az = az;
}

/* util::invert for 5 x 5 (Gauss-Jordan, partial pivoting) */
static int invert5(double m[5][5], double inv[5][5])
{
    double a[5][5];
    double scale = 0.0;
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++) {
            a[i][j] = m[i][j];
            inv[i][j] = i == j ? 1.0 : 0.0;
            double v = f_fabs(m[i][j]);
            if (v > scale)
                scale = v;
        }
    for (int col = 0; col < 5; col++) {
        int piv = col;
        for (int r = col + 1; r < 5; r++)
            if (f_fabs(a[r][col]) > f_fabs(a[piv][col]))
                piv = r;
        double lim = 1e-12 * (scale > 1e-300 ? scale : 1e-300);
        if (f_fabs(a[piv][col]) <= lim)
            return 0;
        for (int c = 0; c < 5; c++) {
            double t = a[col][c];
            a[col][c] = a[piv][c];
            a[piv][c] = t;
            t = inv[col][c];
            inv[col][c] = inv[piv][c];
            inv[piv][c] = t;
        }
        double d = a[col][col];
        for (int c = 0; c < 5; c++) {
            a[col][c] /= d;
            inv[col][c] /= d;
        }
        for (int r = 0; r < 5; r++) {
            if (r == col)
                continue;
            double f = a[r][col];
            if (f != 0.0)
                for (int c = 0; c < 5; c++) {
                    a[r][c] -= f * a[col][c];
                    inv[r][c] -= f * inv[col][c];
                }
        }
    }
    return 1;
}

/* ctn::wrap_ms */
static double wrap_ms(double x)
{
    return x - f_round(x / MS) * MS;
}

static int is_finite(double x)
{
    return x - x == 0.0;
}

/* ctn::solve_set; init = 0 starts from the prior */
static int solve_set(const struct code_obs *obs, const struct eph *const *ephs, int n, double t_c, vec3 prior,
                     const vec3 *init_p, double init_dt, const struct ctn_cfg *cfg, struct ctn_fix *fix)
{
    if (n < 5 || n > MAX_SATS)
        return 0;
    int r = 0;
    for (int i = 1; i < n; i++)
        if (obs[i].metric > obs[r].metric)
            r = i;
    vec3 p = init_p ? *init_p : prior;
    double dt = init_p ? init_dt : 0.0;
    double b = 0.0;
    int64_t whole[MAX_SATS];
    int have_whole = 0;
    double rho[MAX_SATS], res[MAX_SATS], q[5][5];
    int iterations = 0;
    struct rx_frame rx;
    struct sat_geom g, geo[MAX_SATS];
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++)
            q[i][j] = 0.0;
    for (int outer = 0; outer < 4; outer++) {
        rx_frame_init(&rx, p);
        for (int i = 0; i < n; i++)
            sat_geom(ephs[i], &rx, t_c + dt, cfg, &geo[i]);
        double off = wrap_ms(obs[r].phi - geo[r].t_sv);
        int64_t nw[MAX_SATS];
        int same = have_whole;
        for (int i = 0; i < n; i++) {
            nw[i] = (int64_t)f_round((geo[i].t_sv + off - obs[i].phi) / MS);
            if (!have_whole || nw[i] != whole[i])
                same = 0;
        }
        if (same)
            break;
        have_whole = 1;
        double t_c_ms = f_floor(t_c / MS);
        double t_c_frac = t_c - t_c_ms * MS;
        for (int i = 0; i < n; i++) {
            whole[i] = nw[i];
            rho[i] = C_LIGHT * ((t_c_ms - (double)whole[i]) * MS + (t_c_frac - obs[i].phi));
        }
        b = -C_LIGHT * (dt + off);
        for (int it = 0; it < 10; it++) {
            iterations++;
            double hth[5][5], hty[5];
            for (int j = 0; j < 5; j++) {
                hty[j] = 0.0;
                for (int k = 0; k < 5; k++)
                    hth[j][k] = 0.0;
            }
            rx_frame_init(&rx, p);
            for (int i = 0; i < n; i++) {
                sat_geom(ephs[i], &rx, t_c + dt, cfg, &g);
                res[i] = rho[i] - (g.range + g.atm - C_LIGHT * g.clk + b);
                double h[5] = {-g.los.v[0], -g.los.v[1], -g.los.v[2], 1.0, g.range_rate};
                for (int j = 0; j < 5; j++) {
                    hty[j] += h[j] * res[i];
                    for (int k = 0; k < 5; k++)
                        hth[j][k] += h[j] * h[k];
                }
            }
            if (!invert5(hth, q))
                return 0;
            double dx[5] = {0, 0, 0, 0, 0};
            for (int j = 0; j < 5; j++)
                for (int k = 0; k < 5; k++)
                    dx[j] += q[j][k] * hty[k];
            p.v[0] += dx[0];
            p.v[1] += dx[1];
            p.v[2] += dx[2];
            b += dx[3];
            dt += dx[4];
            if (!(is_finite(p.v[0]) && is_finite(p.v[1]) && is_finite(p.v[2]) && is_finite(dt)) || norm(p) > 1e8)
                return 0;
            double step = f_sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2] + dx[3] * dx[3]) + 1e3 * f_fabs(dx[4]);
            if (step < 1e-4)
                break;
        }
    }
    double ss = 0.0;
    rx_frame_init(&rx, p);
    for (int i = 0; i < n; i++) {
        sat_geom(ephs[i], &rx, t_c + dt, cfg, &g);
        res[i] = rho[i] - (g.range + g.atm - C_LIGHT * g.clk + b);
        ss += res[i] * res[i];
    }
    double rms = f_sqrt(ss / (double)n);
    double qe[3][3];
    for (int a = 0; a < 3; a++)
        for (int c = 0; c < 3; c++) {
            double s = 0.0;
            for (int j = 0; j < 3; j++)
                for (int k = 0; k < 3; k++)
                    s += rx.enu[a][j] * q[j][k] * rx.enu[c][k];
            qe[a][c] = s;
        }
    double hd = qe[0][0] + qe[1][1];
    fix->pos = p;
    fix->bias = b;
    fix->dt = dt;
    fix->rms = rms;
    fix->hdop = f_sqrt(hd > 0.0 ? hd : 0.0);
    fix->n = n;
    fix->iterations = iterations;
    for (int i = 0; i < n; i++)
        fix->prns[i] = obs[i].prn;
    fix->n_dropped = 0;
    int plausible = rx.geo.h > -500.0 && rx.geo.h < 10000.0 && norm(sub(p, prior)) <= cfg->max_offset &&
                    f_fabs(dt) <= cfg->max_dt;
    fix->ok = plausible && (n == 5 || rms <= cfg->max_rms);
    return 1;
}

/* ctn::solve: all satellites, then every subset with one (then two)
 * dropped, then all again from the best subset's solution */
int ctn_solve(const struct code_obs *obs, const struct eph *const *ephs, int n, double t_c, vec3 prior,
              const struct ctn_cfg *cfg, struct ctn_fix *fix)
{
    struct ctn_fix first, best, f;
    int have_first = solve_set(obs, ephs, n, t_c, prior, 0, 0.0, cfg, &first);
    if (have_first && first.ok) {
        *fix = first;
        return 1;
    }
    for (int drop = 1; drop <= cfg->max_drop; drop++) {
        if (n < drop + 5)
            break;
        int have_best = 0;
        int out[2] = {0, 1};
        for (;;) {
            struct code_obs o[MAX_SATS];
            const struct eph *e[MAX_SATS];
            int m = 0;
            for (int i = 0; i < n; i++) {
                int skip = 0;
                for (int k = 0; k < drop; k++)
                    if (out[k] == i)
                        skip = 1;
                if (!skip) {
                    o[m] = obs[i];
                    e[m] = ephs[i];
                    m++;
                }
            }
            if (solve_set(o, e, m, t_c, prior, 0, 0.0, cfg, &f) && f.ok && (!have_best || f.rms < best.rms)) {
                f.n_dropped = drop;
                for (int k = 0; k < drop; k++)
                    f.dropped[k] = obs[out[k]].prn;
                best = f;
                have_best = 1;
            }
            /* next subset in lexicographic order (ctn::for_each_subset) */
            int i = drop;
            while (i > 0 && out[i - 1] == n - drop + i - 1)
                i--;
            if (i == 0)
                break;
            out[i - 1]++;
            for (int j = i; j < drop; j++)
                out[j] = out[j - 1] + 1;
        }
        if (have_best) {
            if (solve_set(obs, ephs, n, t_c, prior, &best.pos, best.dt, cfg, &f) && f.ok) {
                *fix = f;
                return 1;
            }
            *fix = best;
            return 1;
        }
    }
    if (have_first)
        *fix = first;
    return have_first;
}
