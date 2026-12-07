// Per-site baths in the seeded thermal_heun.cpp integrator. See gradient_notes.md.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

struct V {
    double x = 0, y = 0, z = 0;
    V operator+(V b) const { return {x+b.x,y+b.y,z+b.z}; }
    V operator-(V b) const { return {x-b.x,y-b.y,z-b.z}; }
    V operator*(double b) const { return {x*b,y*b,z*b}; }
    double dot(V b) const { return x*b.x+y*b.y+z*b.z; }
    V cross(V b) const { return {y*b.z-z*b.y,z*b.x-x*b.z,x*b.y-y*b.x}; }
    V unit() const { return *this*(1/std::sqrt(dot(*this))); }
};
struct Bond { int i,j; V d; };
constexpr double gamma_ps_t = .176086, mu_mev_t = 3*.0578838, k_b = .08617333;
// Readback is portable across C++ struct layouts; process is little-endian on the tested machine.
V read_vec(std::istream& in) {
    V v;
    in.read(reinterpret_cast<char*>(&v.x),sizeof(double));
    in.read(reinterpret_cast<char*>(&v.y),sizeof(double));
    in.read(reinterpret_cast<char*>(&v.z),sizeof(double));
    if(!in) throw std::runtime_error("truncated input");
    return v;
}
void write_vec(std::ostream& out,V v) {
    out.write(reinterpret_cast<const char*>(&v.x),sizeof(double));
    out.write(reinterpret_cast<const char*>(&v.y),sizeof(double));
    out.write(reinterpret_cast<const char*>(&v.z),sizeof(double));
}
int main(int argc, char** argv) try {
    if(argc!=19) throw std::runtime_error(
        "nx ny periodic_y B_T T_K dt_ps steps sample seed noise_substeps J D K alpha initial.bin output.bin mode site_temperature.bin");
    int nx=std::stoi(argv[1]), ny=std::stoi(argv[2]), py=std::stoi(argv[3]), n=nx*ny;
    double B=std::stod(argv[4]), T=std::stod(argv[5]), dt=std::stod(argv[6]);
    int steps=std::stoi(argv[7]), sample=std::stoi(argv[8]);
    std::uint64_t seed=std::stoull(argv[9]);
    int sub=std::stoi(argv[10]);
    double J=std::stod(argv[11]), D=std::stod(argv[12]), K=std::stod(argv[13]), alpha=std::stod(argv[14]);
    std::string mode=argv[17];
    if(nx<1||ny<1||T<0||dt<=0||steps<0||sample<1||steps%sample||sub<1||alpha<0||
       (mode!="spins"&&mode!="single_z"&&mode!="field")||(mode=="single_z"&&n!=1))
        throw std::runtime_error("invalid parameters");
    std::vector<V> s(n), p(n), f(n), b(n), w(n);
    std::ifstream in(argv[15],std::ios::binary);
    for(auto& v:s) {
        v=read_vec(in);
        if(std::abs(v.dot(v)-1)>1e-8) throw std::runtime_error("input spins are not normalized");
    }
    if(in.peek()!=std::ifstream::traits_type::eof()) throw std::runtime_error("extra input bytes");
    std::ofstream out(argv[16],std::ios::binary);
    if(!out) throw std::runtime_error("cannot open binary output");
    std::vector<Bond> bonds;
    std::array<int,3> di{1,0,-1}, dj{0,1,1};
    std::array<V,3> d{{{0,D,0},{-D*std::sqrt(3.)/2,D/2,0},{-D*std::sqrt(3.)/2,-D/2,0}}};
    if(J||D) for(int y=0;y<ny;y++) for(int x=0;x<nx;x++) for(int k=0;k<3;k++){
        int i=(x+di[k]+nx)%nx, j=y+dj[k];
        if(j>=ny&&!py) continue;
        bonds.push_back({y*nx+x,(j%ny)*nx+i,d[k]});
    }
    auto field=[&](const auto& m){
        for(int i=0;i<n;i++) b[i]={0,0,mu_mev_t*B+2*K*m[i].z};
        for(auto bond:bonds){
            auto [i,j,dvec]=bond;
            b[i]=b[i]+m[j]*J-dvec.cross(m[j]);
            b[j]=b[j]+m[i]*J+dvec.cross(m[i]);
        }
        for(int i=0;i<n;i++) b[i]=b[i]*(1/mu_mev_t)+w[i];
    };
    auto vel=[&](V m,V h){
        V torque=m.cross(h);
        return (torque+m.cross(torque)*alpha)*(-gamma_ps_t/(1+alpha*alpha));
    };
    if(mode=="field") {
        field(s);
        for(auto v:b) write_vec(out,v);
        return !out;
    }
    std::mt19937_64 rng(seed);
    // Gaussian increments use the same draw for predictor and corrector. With sub=2
    // each step uses (w1+w2)/sqrt(2), permitting coarse/fine Brownian coupling.
    std::normal_distribution<double> normal;
    std::ifstream temperatures(argv[18],std::ios::binary);
    std::vector<double> sigma(n);
    for(auto& scale:sigma) {
        double site_temp = 0;
        temperatures.read(reinterpret_cast<char*>(&site_temp),sizeof(double));
        if(!temperatures || !std::isfinite(site_temp) || site_temp<0)
            throw std::runtime_error("Invalid site temperature");
        scale=std::sqrt(2*alpha*k_b*site_temp/(gamma_ps_t*mu_mev_t*dt*sub));
    }
    if(temperatures.peek()!=std::ifstream::traits_type::eof())
        throw std::runtime_error("extra temperature bytes");
    const bool noise=std::any_of(sigma.begin(),sigma.end(),[](double x){return x>0;});
    auto save=[&](){
        if(mode=="spins") for(auto v:s) write_vec(out,v);
        else out.write(reinterpret_cast<const char*>(&s[0].z),sizeof(double));
    };
    save();
    for(int k=1;k<=steps;k++){
        if(noise){
            std::fill(w.begin(),w.end(),V{});
            for(int j=0;j<sub;j++) for(auto& v:w)
                v = v + V{normal(rng),normal(rng),normal(rng)};
            for(int j=0;j<n;j++) w[j]=w[j]*sigma[j];
        }
        field(s);
        for(int i=0;i<n;i++){
            f[i]=vel(s[i],b[i]);
            p[i]=(s[i]+f[i]*dt).unit();
        }
        field(p);
        for(int i=0;i<n;i++) s[i]=(s[i]+(f[i]+vel(p[i],b[i]))*(dt/2)).unit();
        if(k%sample==0) save();
    }
    if(!out) throw std::runtime_error("failed writing trajectory");
    return 0;
} catch(const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
