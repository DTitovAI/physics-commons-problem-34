#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

constexpr int bodies = 8, size = 2*bodies-1;
using Vector = std::array<double,size>;
using Points = std::array<std::array<double,2>,bodies>;
using Matrix = std::array<Vector,size>;

int variable(int body, int coordinate) {
    return body == 0 ? (coordinate == 0 ? 0 : -1) : 2*body-1+coordinate;
}

Points unpack(const Vector& v) {
    Points q{};
    for (int i=0; i<bodies; ++i)
        for (int a=0; a<2; ++a) {
            int k=variable(i,a);
            if (k>=0) q[i][a]=v[k];
        }
    return q;
}

Vector gauge(Points q) {
    double cx=0,cy=0;
    for (auto p:q) { cx+=p[0]/bodies; cy+=p[1]/bodies; }
    for (auto& p:q) { p[0]-=cx; p[1]-=cy; }
    auto sq=[](auto p){return p[0]*p[0]+p[1]*p[1];};
    auto far=std::max_element(q.begin(),q.end(),[&](auto p,auto r){return sq(p)<sq(r);});
    std::iter_swap(q.begin(),far);
    double norm=std::sqrt(sq(q[0])), c=q[0][0]/norm, s=q[0][1]/norm;
    Vector v{};
    for (int i=0;i<bodies;++i) {
        v[variable(i,0)] = c*q[i][0]+s*q[i][1];
        if(i) v[variable(i,1)]=-s*q[i][0]+c*q[i][1];
    }
    return v;
}

double equations(const Vector& v, Vector& f, Matrix* jac=nullptr) {
    Points q=unpack(v);
    f=v;
    if (jac) {
        *jac={};
        for(int i=0;i<size;++i) (*jac)[i][i]=1;
    }
    for(int i=0;i<bodies;++i) for(int j=0;j<i;++j){
        double d[2]={q[i][0]-q[j][0],q[i][1]-q[j][1]};
        double r2=d[0]*d[0]+d[1]*d[1];
        if(r2<1e-14) return 1e50;
        double inv=1/(r2*std::sqrt(r2));
        for(int a=0;a<2;++a){
            int ia=variable(i,a), ja=variable(j,a);
            if(ia>=0) f[ia]-=d[a]*inv;
            if(ja>=0) f[ja]+=d[a]*inv;
            if(!jac) continue;
            for(int b=0;b<2;++b){
                int ib=variable(i,b),jb=variable(j,b);
                double deriv=inv*((a==b?1.:0.)-3*d[a]*d[b]/r2);
                if(ia>=0 && ib>=0) (*jac)[ia][ib]-=deriv;
                if(ja>=0 && jb>=0) (*jac)[ja][jb]-=deriv;
                if(ia>=0 && jb>=0) (*jac)[ia][jb]+=deriv;
                if(ja>=0 && ib>=0) (*jac)[ja][ib]+=deriv;
            }
        }
    }
    double residual=0;
    for(double x:f) residual+=x*x;
    return residual;
}

bool solve(Matrix& a, Vector& b){
    for(int k=0;k<size;++k){
        int pivot=k;
        for(int i=k+1;i<size;++i) if(std::abs(a[i][k])>std::abs(a[pivot][k])) pivot=i;
        if(std::abs(a[pivot][k])<1e-13) return false;
        std::swap(a[k],a[pivot]); std::swap(b[k],b[pivot]);
        for(int i=k+1;i<size;++i){
            double scale=a[i][k]/a[k][k];
            for(int j=k+1;j<size;++j) a[i][j]-=scale*a[k][j];
            b[i]-=scale*b[k];
        }
    }
    for(int i=size-1;i>=0;--i){
        for(int j=i+1;j<size;++j) b[i]-=a[i][j]*b[j];
        b[i]/=a[i][i];
    }
    return true;
}

bool root(Vector& v){
    for(int iter=0;iter<65;++iter){
        Vector f; Matrix jac;
        double error=equations(v,f,&jac);
        if(error<1e-23) {
            v=gauge(unpack(v));
            return equations(v,f)<1e-22;
        }
        if(!solve(jac,f)) return false;
        bool accepted=false;
        for(double step=1;step>=1./512;step*=0.5){
            Vector trial,trial_f;
            for(int k=0;k<size;++k) trial[k]=v[k]-step*f[k];
            if(equations(trial,trial_f)<error){
                v=trial; accepted=true; break;
            }
        }
        if(!accepted) return false;
    }
    return false;
}

std::vector<double> distances(const Vector& v){
    Points q=unpack(v);
    std::vector<double> d;
    for(int i=0;i<bodies;++i) for(int j=0;j<i;++j)
        d.push_back(std::hypot(q[i][0]-q[j][0], q[i][1]-q[j][1]));
    std::sort(d.begin(),d.end());
    return d;
}

int main(int argc,char**argv){
    int runs=argc>1?std::atoi(argv[1]):6000;
    unsigned seed=argc>2?std::strtoul(argv[2],nullptr,10):341203;
    std::mt19937 rng(seed);
    std::normal_distribution<double> normal(0,1);
    std::vector<Vector> found;
    std::vector<std::vector<double>> seen;
    int converged=0;
    for(int run=0;run<runs;++run){
        Points q;
        int inner=1+(run/6)%5;
        for(int i=0;i<bodies;++i){
            if(run==0) { q[i]={double(i)-3.5,0}; continue; }
            double x=normal(rng),y=normal(rng);
            if(run%3==1){
                bool in=i<inner; int count=in?inner:bodies-inner;
                double theta=2*std::acos(-1.)*(in?i:i-inner+0.35)/count;
                double radius=in?(inner==1?0.:0.64):1.65;
                x=radius*std::cos(theta)+0.25*x; y=radius*std::sin(theta)+0.25*y;
            }else if(run%3==2) y*=0.23;
            q[i]={x,y};
        }
        auto v=gauge(q);
        if(!root(v)) continue;
        ++converged;
        auto d=distances(v);
        bool duplicate=false;
        for(const auto& old:seen)
            if(std::equal(d.begin(),d.end(),old.begin(),[](double a,double b){return std::abs(a-b)<1e-7;}))
                { duplicate=true; break; }
        if(!duplicate){seen.push_back(d);found.push_back(v);std::cerr<<"class "<<found.size()<<" at start "<<run<<"\n";}
    }
    std::cout<<std::setprecision(17)<<"{\"n\":8,\"ccs\":[";
    for(size_t k=0;k<found.size();++k){
        if(k) std::cout<<",";
        std::cout<<"\n["; auto q=unpack(found[k]);
        for(int i=0;i<bodies;++i){
            if(i)std::cout<<",";
            std::cout<<"[";
            for(int j=0;j<2;++j){
                if(j)std::cout<<",";
                double width=i==0 && j==1 ? 0 : 2e-9;
                std::cout<<"["<<q[i][j]-width<<","<<q[i][j]+width<<"]";
            }
            std::cout<<"]";
        }
        std::cout<<"]";
    }
    std::cout<<"\n]}\n";
    std::cerr<<"seed "<<seed<<", starts "<<runs<<", converged "<<converged<<", distinct candidates "<<found.size()<<"\n";
}
