// Counts Barton n-molecule anchors in a unit-density flat four-dimensional slab.
// Compile with g++ -O3 -std=c++17 sprinkle4.cpp -o sprinkle4
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>
struct Point { double u,x,y,z; };
using Counts = std::array<int,3>;
double periodic(double a, double b, double L) {
    const double d=std::abs(a-b); return std::min(d,L-d);
}
int classify(const Point& p, const Point& q, double L) {
    const double du=p.u-q.u, dx=p.x-q.x;
    if(du<=0 || std::abs(dx)>=du) return 0;
    const double dy=periodic(p.y,q.y,L), dz=periodic(p.z,q.z,L);
    if(dx*dx+dy*dy+dz*dz>=du*du) return 0;
    return q.x< -q.u ? 1 : -1;
}
Counts grid_count(const std::vector<Point>& points,double L) {
    const int nx=std::max(1,static_cast<int>(std::floor(L)));
    const double width=L/nx;
    std::vector<std::vector<int>> cells(nx*nx);
    for(size_t i=0;i<points.size();++i) {
        auto p=points[i]; cells[static_cast<int>(p.y/width)*nx+static_cast<int>(p.z/width)].push_back(i);
    }
    Counts hist{};
    for(const Point& p:points) {
        if(std::abs(p.x)>=p.u) continue;
        const int a=static_cast<int>(p.y/width), b=static_cast<int>(p.z/width);
        const int radius=static_cast<int>(std::ceil(p.u/width));
        if(2*radius+1>nx) throw std::runtime_error("Grid overlaps its own torus image");
        int count=0; bool allowed=true;
        for(int i=a-radius;i<=a+radius&&allowed;i++) {
            for(int j=b-radius;j<=b+radius&&allowed;j++) {
                const auto& cell=cells[((i+nx)%nx)*nx+(j+nx)%nx];
                for(int index:cell) {
                    const int k=classify(p,points[index],L);
                    if(k<0 || (k>0 && ++count>3)) {allowed=false; break;}
                }
            }
        }
        if(allowed && count>0) ++hist[count-1];
    }
    return hist;
}
Counts brute_count(const std::vector<Point>& points,double L) {
    Counts hist{};
    for(const Point& p:points) {
        if(std::abs(p.x)>=p.u) continue;
        int n=0; bool allowed=true;
        for(const auto& q:points){
            const int k=classify(p,q,L);
            if(k<0){allowed=false; break;}
            n+=k;
        }
        if(allowed && n>=1 && n<=3) ++hist[n-1];
    }
    return hist;
}
int main(int argc,char** argv){
    if(argc!=5) {std::cerr<<"Usage: sprinkle4 REPS T L SEED\n";return 1;}
    const int reps=std::stoi(argv[1]);
    const double T=std::stod(argv[2]),L=std::stod(argv[3]);
    std::mt19937_64 rng(std::stoull(argv[4]));
    if(L<=4*T || T<=0 || reps<=0) return 1;
    std::uniform_real_distribution<double> unif(0,1);
    std::poisson_distribution<int> poisson(4*T*T*L*L);
    std::cout<<"H1,H2,H3\n";
    for(int i=0;i<reps;++i) {
        std::vector<Point> pts(poisson(rng));
        for(auto& p:pts) p=Point{T*unif(rng),2*T*(2*unif(rng)-1),L*unif(rng),L*unif(rng)};
        auto h=grid_count(pts,L);
        if(i<3 && h!=brute_count(pts,L)) {std::cerr<<"Cross-check failure\n";return 2;}
        std::cout<<h[0]<<','<<h[1]<<','<<h[2]<<'\n';
    }
}
