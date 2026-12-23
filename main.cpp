#include <iostream>
#include <cmath>
#include <iomanip>
#include <vector>
#include <algorithm>
using namespace std;

constexpr double PI = 3.14159265358979323846;
constexpr double G = 4.0 * PI * PI;

struct Body {
    double m;
    double x, y;
    double vx, vy;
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
    return d;
}

void advance_state(const vector<Body>& base, const vector<Deriv>& k, double scale, vector<Body> & out) {
    for(size_t i = 0; i < base.size(); i++){
        out[i].m = base[i].m;
        out[i].x = base[i].x + scale * k[i].dx;
        out[i].y = base[i].y + scale * k[i].dy;
        out[i].vx = base[i].vx + scale * k[i].dvx;
        out[i].vy = base[i].vy + scale * k[i].dvy;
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

double energy (const vector<Body>& bodies) {
    const size_t n = bodies.size();
    double kinetic = 0.0;
    double potential = 0.0;

    for(size_t i = 0; i < n; i++){
        double v2 = bodies[i].vx * bodies[i].vx + bodies[i].vy * bodies[i].vy;
        kinetic += 0.5 * bodies[i].m * v2;

        for(size_t j = i + 1; j < n; j++){
            double dx = bodies[j].x - bodies[i].x;
            double dy = bodies[j].y - bodies[i].y;
            double r = hypot(dx, dy);
            potential -= G * bodies[i].m * bodies[j].m / r;
        }
    }
    return kinetic + potential;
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

double run_earth_experiment(int steps_per_year, int years) {
    const double m_earth = 3.003e-6;
    const double r_earth = 1.0;
    const double v_earth = sqrt(G * (1.0 + m_earth) / r_earth);

    vector<Body> bodies = {
        {1.0, 0.0, 0.0, 0.0, 0.0}, {m_earth, r_earth, 0.0, 0.0, v_earth}
    };
    center_of_mass_frame(bodies);

    const double E0 = energy(bodies);
    const double dt = 1.0 / steps_per_year;
    double max_err = 0.0;

    for(int year = 0; year < years; year++){
        for(int step = 0; step < steps_per_year; step++){
            rk4_step(bodies, dt);
        }
        double err = abs(energy(bodies) / E0 - 1.0);
        max_err = max(max_err, err);
    }
    return max_err;
}

double run_jupiter_saturn(int steps_per_orbit, int jup_orbits) {
    const double m_star = 1.0;

    const double m_jup = 9.55e-4;
    const double r_jup = 5.2;
    const double v_jup = sqrt(G * (m_star + m_jup) / r_jup);

    const double m_sat = 2.86e-4;
    const double r_sat = 9.58;
    const double v_sat = sqrt(G * (m_star + m_sat) / r_sat);

    vector<Body> bodies = {
        {m_star, 0.0, 0.0, 0.0, 0.0}, {m_jup, r_jup, 0.0, 0.0, v_jup}, {m_sat, r_sat, 0.0, 0.0, v_sat}
    };
    center_of_mass_frame(bodies);

    const double T_jup = 2.0 * PI * sqrt(r_jup * r_jup * r_jup / (G * (m_star + m_jup)));
    const double dt = T_jup / steps_per_orbit;
    const double E0 = energy(bodies);
    double max_err = 0.0;

    for(int orbit = 1; orbit <= jup_orbits; orbit++){
        for(int step = 0; step < steps_per_orbit; step++){
            rk4_step(bodies, dt);
        }
        double err = abs(energy(bodies) / E0 - 1.0);
        max_err = max(max_err, err);
    }
    return max_err;
}

int main() {
    cout << "=== 1. Earth RK4 Convergence (100 years) ===\n";
    cout << scientific << setprecision(4);

    vector<int> earth_steps = {50, 100, 200, 1000, 10000};
    for(int steps : earth_steps){
        double max_err = run_earth_experiment(steps, 100);
        cout << "Steps/yr" << setw(6) << steps << "    |    Max |E/E0 - 1|: " << max_err << "\n";
    }

    cout << "\n=== 2. Star + Jupiter + Saturn (10,000 Jupiter orbits) ===\n";
    vector<int> js_steps = {50, 100, 150, 200, 300, 500, 1000};
    for(int steps : js_steps){
        double max_err = run_jupiter_saturn(steps, 10000);
        cout << "Steps/orbit" << setw(4) << steps << "  |  Max |E/E0 - 1|: " << max_err << (max_err < 1e-6 ? "  [OK < 1e-6]" : "") << "\n";
    }
    return 0;
}
