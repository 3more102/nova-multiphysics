#include "nova/physics/coherent_two_port.hpp"
#include <array>
#include <iostream>
#include <stdexcept>

namespace {
void near(double a,double b,double tol,const char* msg) {
    if (!std::isfinite(a) || std::abs(a-b)>tol) throw std::runtime_error(msg);
}

void complex_near(nova::optics::Complex actual, nova::optics::Complex expected,
                  const char* message) {
    near(std::abs(actual - expected), 0.0, 1e-12, message);
}

void verify_single_film(double lambda, double left, double right, double angle,
                        nova::optics::Polarization pol, nova::optics::Layer film) {
    using namespace nova::optics;
    const std::array<Layer, 1> layers{film};
    const auto s = coherent_two_port(lambda, left, right, angle, pol, layers);
    const double transverse = left * std::sin(angle);
    const auto admittance = [&](Complex n, Complex q) {
        return pol == Polarization::te ? q : n * n / q;
    };
    const Complex q = std::sqrt(film.index * film.index - transverse * transverse);
    const Complex y = admittance(film.index, q);
    const double yl = admittance(left, left * std::cos(angle)).real();
    const double yr = admittance(right, std::sqrt(right * right - transverse * transverse)).real();

    // Sum the film's round trips explicitly. Port transmissions include
    // the flux normalization at the two different lossless exterior faces.
    const Complex rl = (yl - y) / (yl + y);
    const Complex rr = (yr - y) / (yr + y);
    const Complex phase = std::exp(Complex{0, 2 * std::numbers::pi_v<double>
                                             * film.thickness_m / lambda} * q);
    const Complex round_trip = phase * phase;
    const Complex den = 1.0 - rl * rr * round_trip;
    const Complex expected_left = (rl - rr * round_trip) / den;
    const Complex expected_right = (rr - rl * round_trip) / den;
    const Complex expected_transmission =
        (4.0 * std::sqrt(yl * yr) * y / ((yl + y) * (yr + y))) * phase / den;
    complex_near(s.s11, expected_left, "oblique complex S11");
    complex_near(s.s22, expected_right, "oblique complex S22");
    complex_near(s.s12, expected_transmission, "oblique complex S12");
    complex_near(s.s21, expected_transmission, "oblique complex S21");

    const Complex a{0.64, -0.22};
    const Complex b{-0.19, 0.88};
    const auto power = coherent_power(s, a, b);
    const Complex out_left = expected_left * a + expected_transmission * b;
    const Complex out_right = expected_transmission * a + expected_right * b;
    complex_near(power.outgoing_left, out_left, "oblique left coherent superposition");
    complex_near(power.outgoing_right, out_right, "oblique right coherent superposition");
    near(power.absorbed_power,
         std::norm(a) + std::norm(b) - std::norm(out_left) - std::norm(out_right),
         1e-12, "oblique coherent absorbed power");
}
}
int main() {
    using namespace nova::optics;
    constexpr double lambda=1.55e-6;
    try {
        for (auto pol : {Polarization::te,Polarization::tm}) {
            verify_single_film(lambda, 1.35, 1.1, 0.58, pol, {{2.1, 0.22}, lambda / 4});
            verify_single_film(lambda, 1.0, 1.65, 0.63, pol, {{1.23, 0.0}, lambda / 3});
            const auto bare=coherent_two_port(lambda,1.0,1.7,0.4,pol,{});
            near(bare.minimum_absorptance,0,1e-12,"lossless minimum");
            near(bare.maximum_absorptance,0,1e-12,"lossless maximum");
            near(std::abs(bare.s12-bare.s21),0,1e-12,"reciprocity");
            near(coherent_power(bare,{1,0},{0.3,0.7}).absorbed_power,0,1e-12,"unitarity");
            const std::array<Layer,3> asym{{{{2.0,0.1},lambda/5},
                {{1.4,0.0},lambda/7},{{1.8,0.3},lambda/3}}};
            const auto s=coherent_two_port(lambda,1.0,1.5,0.5,pol,asym);
            const auto one=oblique_incidence_stack(lambda,1,1.5,0.5,pol,asym);
            near(coherent_power(s,1,0).absorbed_power,one.absorptance,1e-12,"one-port parity");
            for(int j=0;j<64;++j) {
                const Complex phase=std::polar(1.0,2*std::numbers::pi_v<double>*j/64);
                const double a=coherent_power(s,1,phase).absorbed_power/2;
                if(a<s.minimum_absorptance-1e-12 || a>s.maximum_absorptance+1e-12)
                    throw std::runtime_error("coherent bounds");
            }
        }
        const Complex n{2.0,0.3};
        const double d=lambda/5;
        const std::array<Layer,1> film{{{n,d}}};
        const auto slab=coherent_two_port(lambda,1,1,0,Polarization::te,film);
        const Complex rho=(1.0-n)/(1.0+n);
        const Complex p=std::exp(Complex{0,2*std::numbers::pi_v<double>*d/lambda}*n);
        // Independent even/odd Fabry-Perot scattering eigenvalues.
        const double even=1-std::norm((rho+p)/(1.0+rho*p));
        const double odd=1-std::norm((rho-p)/(1.0-rho*p));
        near(coherent_power(slab,1,1).absorbed_power/2,even,1e-12,"even eigenchannel");
        near(coherent_power(slab,1,-1).absorbed_power/2,odd,1e-12,"odd eigenchannel");
        near(slab.minimum_absorptance,std::min(even,odd),1e-12,"minimum eigenvalue");
        near(slab.maximum_absorptance,std::max(even,odd),1e-12,"maximum eigenvalue");
        if(std::abs(even-odd)<0.01) throw std::runtime_error("phase contrast fixture");
        near(coherent_power(slab,0,0).absorbed_power,0,0,"zero excitation");
        bool rejected=false;
        try { (void)coherent_two_port(lambda,1.5,1,1.0,Polarization::te,{}); }
        catch(const std::domain_error&) { rejected=true; }
        if(!rejected) throw std::runtime_error("evanescent port rejection");
        std::cout<<"Coherent optical two-port tests passed\n";
    } catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
}
