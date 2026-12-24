#include <iostream>
#include <cmath>
#include <iomanip>
#include <vector>
#include <algorithm>
#include <fstream>
#include <filesystem>
#include <stdexcept>
#include <string>
using namespace std;

constexpr double PI = 3.14159265358979323846;
constexpr double G = 4.0 * PI * PI;

struct Body {
    double m;
    double x, y;
    double vx, vy;
    double tau_a = INFINITY;
    double tau_e = INFINITY;
};

struct Accel {
    double ax = 0.0;
    double ay = 0.0;
};

struct Deriv {
    double dx = 0.0, dy = 0.0;
    double dvx = 0.0, dvy = 0.0;
};

vector<Accel> accelerations(const vector<Body>& bodies) {
    const size_t n = bodies.size();
    vector<Accel> acc(n);

    for(size_t i = 0; i < n; i++){
        for(size_t j = i + 1; j < n; j++){
            double dx = bodies[j].x - bodies[i].x;
            double dy = bodies[j].y - bodies[i].y;
            double r2 = dx * dx + dy * dy;
            double inv_r3 = 1.0 / (r2 * sqrt(r2));

            double factor_i = G * bodies[j].m * inv_r3;
            double factor_j = G * bodies[i].m * inv_r3;

            acc[i].ax += factor_i * dx;
            acc[i].ay += factor_i * dy;

            acc[j].ax -= factor_j * dx;
            acc[j].ay -= factor_j * dy;
        }
    }
    return acc;
}

vector<Deriv> derivative(const vector<Body>& bodies) {
    const size_t n = bodies.size();
    vector<Accel> acc = accelerations(bodies);
    vector<Deriv> d(n);

    for(size_t i = 0; i < n; i++){
        d[i] = {bodies[i].vx, bodies[i].vy, acc[i].ax, acc[i].ay};
    }

    const Body& star = bodies[0];
    for(size_t i = 1; i < n; i++){
        const Body& p = bodies[i];
        double rx = p.x - star.x;
        double ry = p.y - star.y;
        double vx = p.vx - star.vx;
        double vy = p.vy - star.vy;

        double ax_disk = 0.0;
        double ay_disk = 0.0;

        double inv_tau_a = 1.0 / p.tau_a;
        ax_disk += -vx * 0.5 * inv_tau_a;
        ay_disk += -vy * 0.5 * inv_tau_a;

        double inv_tau_e = 1.0 / p.tau_e;
        double r2 = rx * rx + ry * ry;
        double rdotv = rx * vx + ry * vy;
        double coeff_e = -2.0 * rdotv / r2 * inv_tau_e;
        ax_disk += coeff_e * rx;
        ay_disk += coeff_e * ry;

        d[i].dvx += ax_disk;
        d[i].dvy += ay_disk;

        double mass_ratio = p.m / star.m;
        d[0].dvx -= mass_ratio * ax_disk;
        d[0].dvy -= mass_ratio * ay_disk;
    }

    return d;
}

void advance_state(const vector<Body>& base, const vector<Deriv>& k, double scale, vector<Body> & out) {
    for(size_t i = 0; i < base.size(); i++){
        out[i].m = base[i].m;
        out[i].x = base[i].x + scale * k[i].dx;
        out[i].y = base[i].y + scale * k[i].dy;
        out[i].vx = base[i].vx + scale * k[i].dvx;
        out[i].vy = base[i].vy + scale * k[i].dvy;
        out[i].tau_a = base[i].tau_a;
        out[i].tau_e = base[i].tau_e;
    }
}

void rk4_step(vector<Body> & bodies, double dt) {
    const size_t n = bodies.size();
    vector<Body> tmp(n);

    vector<Deriv> k1 = derivative(bodies);

    advance_state(bodies, k1, 0.5 * dt, tmp);
    vector<Deriv> k2 = derivative(tmp);

    advance_state(bodies, k2, 0.5 * dt, tmp);
    vector<Deriv> k3 = derivative(tmp);

    advance_state(bodies, k3, dt, tmp);
    vector<Deriv> k4 = derivative(tmp);

    const double c = dt / 6.0;
    for(size_t i = 0; i < n; i++){
        bodies[i].x += c * (k1[i].dx + 2.0 * k2[i].dx + 2.0 * k3[i].dx + k4[i].dx);
        bodies[i].y += c * (k1[i].dy + 2.0 * k2[i].dy + 2.0 * k3[i].dy + k4[i].dy);
        bodies[i].vx += c * (k1[i].dvx + 2.0 * k2[i].dvx + 2.0 * k3[i].dvx + k4[i].dvx);
        bodies[i].vy += c * (k1[i].dvy + 2.0 * k2[i].dvy + 2.0 * k3[i].dvy + k4[i].dvy);
    }
}

void center_of_mass_frame(vector<Body>& bodies) {
    double total_m = 0.0;
    double cx = 0.0, cy = 0.0;
    double cvx = 0.0, cvy = 0.0;

    for(const auto& b : bodies){
        total_m += b.m;
        cx += b.m * b.x;
        cy += b.m * b.y;
        cvx += b.m * b.vx;
        cvy += b.m * b.vy;
    }

    cx /= total_m;
    cy /= total_m;
    cvx /= total_m;
    cvy /= total_m;

    for(auto& b : bodies){
        b.x -= cx;
        b.y -= cy;
        b.vx -= cvx;
        b.vy -= cvy;
    }
}

double semimajor_axis(const Body& planet, const Body& star) {
    double rx = planet.x - star.x;
    double ry = planet.y - star.y;
    double vx = planet.vx - star.vx;
    double vy = planet.vy - star.vy;

    double r = hypot(rx, ry);
    double v2 = vx * vx + vy * vy;
    double mu = G * (star.m + planet.m);

    double inv_a = 2.0 / r - v2 / mu;
    return 1.0 / inv_a;
}

double eccentricity(const Body& planet, const Body& star) {
    double rx = planet.x - star.x;
    double ry = planet.y - star.y;
    double vx = planet.vx - star.vx;
    double vy = planet.vy - star.vy;

    double r = hypot(rx, ry);
    double v2 = vx * vx + vy * vy;
    double rdotv = rx * vx + ry * vy;
    double mu = G * (star.m + planet.m);

    double c1 = v2 / mu - 1.0 / r;
    double c2 = rdotv / mu;
    double ex = c1 * rx - c2 * vx;
    double ey = c1 * ry - c2 * vy;

    return hypot(ex, ey);
}

double total_angular_momentum(const vector<Body>& bodies) {
    double L = 0.0;
    for(const auto& b : bodies){
        L += b.m * (b.x * b.vy - b.y * b.vx);
    }
    return L;
}

bool run_test_migration() {
    const double m_star = 1.0;
    const double m_p = 3.003e-6;
    const double a0 = 1.0;
    const double mu = G * (m_star + m_p);
    const double v0 = sqrt(mu / a0);

    vector<Body> bodies = {
        {m_star, 0.0, 0.0, 0.0, 0.0, INFINITY, INFINITY}, {m_p, a0, 0.0, 0.0, v0, 2000.0, INFINITY}
    };
    center_of_mass_frame(bodies);

    const int steps_per_year = 1000;
    const int years = 2000;
    const double dt = 1.0 / steps_per_year;

    for(int step = 0; step < years * steps_per_year; step++){
        rk4_step(bodies, dt);
    }

    const double tol_pct = 1.0;
    double a_final = semimajor_axis(bodies[1], bodies[0]);
    double a_expected = a0 * exp(-1.0);
    double rel_err = abs(a_final - a_expected) / a_expected * 100.0;
    bool pass = (rel_err < tol_pct);

    cout << "=== Test 1: Migration (a0 = 1 AU, tau_a = 2000 yr, t = 2000 yr) ===\n";
    cout << fixed << setprecision(6);
    cout << "a_final    = " << a_final << " AU\n";
    cout << "a_expected = " << a_expected << " AU (rel error: " << setprecision(3) << rel_err << "%, tol: < " << tol_pct << "%)  [" << (pass ? "PASS" : "FAIL") << "]\n\n";

    return pass;
}

bool run_test_eccentricity_damping() {
    const double m_star = 1.0;
    const double m_p = 3.003e-6;
    const double a0 = 1.0;
    const double e0 = 0.05;
    const double mu = G * (m_star + m_p);
    
    const double x0 = a0 * (1.0 - e0);
    const double vy0 = sqrt(mu * (1.0 + e0) / (a0 * (1.0 - e0)));

    vector<Body> bodies{
        {m_star, 0.0, 0.0, 0.0, 0.0, INFINITY, INFINITY}, {m_p, x0, 0.0, 0.0, vy0, INFINITY, 1000.0}
    };
    center_of_mass_frame(bodies);

    const double L0 = total_angular_momentum(bodies);
    const int steps_per_year = 1000;
    const int years = 1000;
    const double dt = 1.0 / steps_per_year;

    for(int step = 0; step < years * steps_per_year; step++){
        rk4_step(bodies, dt);
    }

    const double tol_e_pct = 3.0;
    const double tol_L = 1e-8;

    double e_final = eccentricity(bodies[1], bodies[0]);
    double e_expected = e0 * exp(-1.0);
    double rel_err = abs(e_final - e_expected) / e_expected * 100;
    double L_final = total_angular_momentum(bodies);
    double L_rel_diff = abs(L_final - L0) / abs(L0);

    bool pass_e = (rel_err < tol_e_pct);
    bool pass_L = (L_rel_diff < tol_L);
    bool pass = pass_e && pass_L;

    cout << "=== Test 2: Eccentricity Damping (e0=0.05, tau_e=1000 yr, t=1000 yr) ===\n";
    cout << fixed << setprecision(6);
    cout << "e_final    = " << e_final << "\n";
    cout << "e_expected = " << e_expected << " (rel error: " << setprecision(3) << rel_err << "%, tol: < " << tol_e_pct << "%)  [" << (pass_e ? "PASS" : "FAIL") << "]\n";
    cout << scientific << setprecision(3);
    cout << "|L/L0 - 1| = " << L_rel_diff << " (tol: < " << tol_L << ")  [" << (pass_L ? "PASS" : "FAIL") << "]\n";
    cout << "Overall Test 2: [" << (pass ? "PASS" : "FAIL") << "]\n\n";

    return pass;
}

bool run_jupiter_saturn_migration(double tau_a2, double q, const string& out_path) {
    const double m_star = 1.0;

    const double m_jup = 9.55e-4;
    const double a_jup = 5.2;
    const double v_jup = sqrt(G * (m_star + m_jup) / a_jup);
    
    const double m_sat = q * m_jup;
    const double a_sat = 9.07;
    const double v_sat = sqrt(G * (m_star + m_sat) / a_sat);

    const double tau_e = tau_a2 / 100.0;

    vector<Body> bodies = {
        {m_star, 0.0, 0.0, 0.0, 0.0, INFINITY, INFINITY}, {m_jup, a_jup, 0.0, 0.0, v_jup, INFINITY, tau_e}, {m_sat, a_sat, 0.0, 0.0, v_sat, tau_a2, tau_e}
    };
    center_of_mass_frame(bodies);

    const double T_jup = 2.0 * PI * sqrt(a_jup * a_jup * a_jup / (G * (m_star + m_jup)));
    const double dt = T_jup / 1000.0;
    const double total_time = 0.6 * tau_a2;
    const double output_interval = total_time / 2000.0;

    filesystem::path path(out_path);
    if(!path.parent_path().empty()){
        filesystem::create_directories(path.parent_path());
    }

    ofstream csv(out_path);
    if (!csv.is_open()){
        cerr << "Error: could not open output file: " << out_path << "\n";
        return false;
    }
    csv << "t,x0,y0,vx0,vy0,x1,y1,vx1,vy1,x2,y2,vx2,vy2\n";
    csv << setprecision(12);

    auto record_snapshot = [&](double t) {
        csv << t;
        for(const auto& b : bodies){
            csv << "," << b.x << "," << b.y << "," << b.vx << "," << b.vy;
        }
        csv << "\n";
    };

    double t = 0.0;
    double next_output = 0.0;
    record_snapshot(t);
    next_output += output_interval;

    while(t < total_time){
        rk4_step(bodies, dt);
        t += dt;

        if(t >= next_output - 0.5 * dt){
            record_snapshot(t);
            next_output += output_interval;
        }
    }

    csv.close();
    cout << "Done: tau_a2= " << tau_a2 << " q=" << q << " -> " << out_path << "\n";
    return true;
}

int main(int argc, char* argv[]) {
    if(argc == 1){
        bool test1_ok = run_test_migration();
        bool test2_ok = run_test_eccentricity_damping();
        if(!test1_ok || !test2_ok){
            cerr << "Unit tests FAILED.\n";
            return 1;
        }
        return 0;
    }

    if(argc !=4){
        cerr << "Usage\n" << "  " << argv[0] << "                     (run unit tests)\n" << "  " << argv[0] << " <tau_a2> <q> <out>  (run Jupiter + Saturn)\n";
        return 1;
    }

    double tau_a2 = 0.0;
    double q = 0.0;
    try{
        tau_a2 = stod(argv[1]);
        q = stod(argv[2]);
    } catch(const exception& e){
        cerr << "Error passing arguments: " << e.what() << "\n";
        return 1;
    }

    if(!isfinite(tau_a2) || tau_a2 <= 0.0 || !isfinite(q) || q <= 0){
        cerr << "Error: tau_a2 and q must be positive finite numbers.\n";
        return 1;
    }

    return run_jupiter_saturn_migration(tau_a2, q, argv[3]) ? 0 : 1;
}
