// Exhaust the doubly reflection-symmetric eight-body equations in four variables.
// Build with -fno-fast-math -ffp-contract=off. See README.md for the proof.
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef BODY_CHECK
#pragma STDC FENV_ACCESS ON
#endif
constexpr int dim = 4;
struct Interval { double lo=0, hi=0; };
using Box = std::array<Interval,dim>;
using Matrix = std::array<Box,dim>;
using Row = std::array<int,dim>;
using Doubles = std::array<double,dim>;
using Preconditioner = std::array<Doubles,dim>;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr double distance_floor = 1.0 / 256;
double down(double x) { return std::nextafter(x,-inf); }
double up(double x) { return std::nextafter(x,inf); }
Interval exact(double x) { return {x,x}; }
#ifdef BODY_CHECK
// All operations here run in FE_UPWARD. Negating the upward result of a
// negated exact expression rounds toward minus infinity.
double lower_product(double a,double b) { return -((-a)*b); }
Interval operator+(Interval a, Interval b) { return {-((-a.lo)-b.lo),a.hi+b.hi}; }
Interval operator-(Interval a, Interval b) { return {-(b.hi-a.lo),a.hi-b.lo}; }
Interval operator-(Interval a) { return {-a.hi,-a.lo}; }
Interval operator*(Interval a, Interval b) {
    return {std::min({lower_product(a.lo,b.lo),lower_product(a.lo,b.hi),
                      lower_product(a.hi,b.lo),lower_product(a.hi,b.hi)}),
            std::max({a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi})};
}
Interval times(Interval a, double n) {
    if(n==0) return {};
    return n>0 ? Interval{lower_product(a.lo,n),a.hi*n} : Interval{lower_product(a.hi,n),a.lo*n};
}
Interval square(Interval a) {
    return {a.lo<=0 && a.hi>=0 ? 0 : std::min(lower_product(a.lo,a.lo),lower_product(a.hi,a.hi)),
            std::max(a.lo*a.lo,a.hi*a.hi)};
}
Interval positive_inverse(Interval a) {
    if(!(a.lo>0)) throw std::runtime_error("nonpositive inverse");
    return {-((-1.)/a.hi),1./a.lo};
}
#else
Interval operator+(Interval a, Interval b) { return {down(a.lo+b.lo),up(a.hi+b.hi)}; }
Interval operator-(Interval a, Interval b) { return {down(a.lo-b.hi),up(a.hi-b.lo)}; }
Interval operator-(Interval a) { return {-a.hi,-a.lo}; }
Interval operator*(Interval a, Interval b) {
    double p=a.lo*b.lo, q=a.lo*b.hi, r=a.hi*b.lo, s=a.hi*b.hi;
    return {down(std::min({p,q,r,s})),up(std::max({p,q,r,s}))};
}
Interval times(Interval a, double n) {
    if(n==0) return {};
    if(n==1) return a;
    if(n==-1) return -a;
    if(n>0) return {down(a.lo*n),up(a.hi*n)};
    return {down(a.hi*n),up(a.lo*n)};
}
Interval square(Interval a) {
    double l=a.lo*a.lo, h=a.hi*a.hi;
    return {a.lo<=0 && a.hi>=0 ? 0 : down(std::min(l,h)),up(std::max(l,h))};
}
Interval positive_inverse(Interval a) {
    if(!(a.lo>0)) throw std::runtime_error("nonpositive inverse");
    return {down(1/a.hi),up(1/a.lo)};
}
#endif
Interval positive_sqrt(Interval a) {
    if(!(a.lo>=0)) throw std::runtime_error("negative square root");
    return {a.lo==0 ? 0 : down(std::sqrt(a.lo)),up(std::sqrt(a.hi))};
}
bool misses_zero(Interval x) { return x.lo>0 || x.hi<0; }
bool empty(Interval x) { return x.lo>x.hi; }
Interval meet(Interval a,Interval b) { return {std::max(a.lo,b.lo),std::min(a.hi,b.hi)}; }
double mid(Interval a) { return std::clamp(a.lo+(a.hi-a.lo)/2,a.lo,a.hi); }
double magnitude(Interval a) { return std::max(std::abs(a.lo),std::abs(a.hi)); }
Interval linear(const Row& row,const Box& v) {
    Interval sum{};
    bool first=true;
    for(int i=0;i<dim;++i) if(row[i]) {
        Interval term=times(v[i],row[i]);
        sum=first ? term : sum+term; first=false;
    }
    return sum;
}
Row difference(int p,int q) {
    Row row{};
    if(p) row[std::abs(p)-1]+=p>0?1:-1;
    if(q) row[std::abs(q)-1]-=q>0?1:-1;
    for(int coefficient:row) if(coefficient) {
        if(coefficient<0) for(int& c:row) c=-c;
        break;
    }
    return row;
}

struct PairType { Row x,y; int multiplicity; bool has_x,has_y; };
struct Model {
    std::string name;
    Row weights{};
    std::vector<PairType> pairs;
    std::vector<std::pair<int,int>> ordered;
    std::vector<std::array<int,2>> points;
    explicit Model(const std::string& kind):name(kind) {
        int index=0,previous_x=-1,previous_y=-1;
        for(char orbit:kind) {
            if(orbit=='R') {
                int x=++index,y=++index;
                for(int sign_x:{-1,1}) for(int sign_y:{-1,1}) points.push_back({sign_x*x,sign_y*y});
            } else {
                int k=index++;
                int& previous=orbit=='X'?previous_x:previous_y;
                if(previous>=0) ordered.push_back({previous,k});
                previous=k;
                for(int sign:{-1,1}) points.push_back({orbit=='X'?sign*(k+1):0,orbit=='Y'?sign*(k+1):0});
            }
        }
        if(index!=dim || points.size()!=8) throw std::runtime_error("bad orbit model");
        for(auto point:points) for(int c:point) if(c) ++weights[std::abs(c)-1];
        std::map<std::pair<Row,Row>,int> counts;
        for(size_t i=0;i<points.size();++i) for(size_t j=0;j<i;++j)
            ++counts[{difference(points[i][0],points[j][0]),difference(points[i][1],points[j][1])}];
        for(auto entry:counts) {
            auto [x,y]=entry.first;
            pairs.push_back({x,y,entry.second,x!=Row{},y!=Row{}});
        }
    }
};

struct Evaluation {
    Box f{},force{};
    Matrix jac{};
    bool excluded=false, smooth=true;
};
#ifndef BODY_CHECK
Evaluation evaluate(const Model& model,const Box& v,bool need_jac,bool exclude) {
    Evaluation out;
    Interval inertia{},potential{};
    for(int i=0;i<dim;++i) {
        out.jac[i][i]=exact(model.weights[i]);
        inertia=inertia+times(square(v[i]),model.weights[i]);
    }
    for(const auto& p:model.pairs) {
        Interval dx=linear(p.x,v),dy=linear(p.y,v);
        Interval xx=square(dx), yy=square(dy);
        Interval r2=p.has_x && p.has_y ? xx+yy : (p.has_x?xx:yy);
        if(r2.hi<distance_floor*distance_floor) {
            if(!exclude) throw std::runtime_error("singular trial certificate");
            out.excluded=true;return out;
        }
        if(r2.lo<distance_floor*distance_floor) out.smooth=false;
        // Only the zeroth-order tests may use this bound when it clips the box.
        r2.lo=std::max(r2.lo,distance_floor*distance_floor);
        Interval inv2=positive_inverse(r2), inv=positive_sqrt(inv2), inv3=inv*inv2;
        potential=potential+times(inv,p.multiplicity);
        Interval fx{},fy{},hxx{},hyy{},hxy{};
        if(!p.has_x || !p.has_y) {
            bool horizontal=p.has_x;
            Interval u=horizontal?dx:dy;
            Interval along=u.lo>=0 ? inv2 : (u.hi<=0 ? -inv2 : Interval{-inv2.hi,inv2.hi});
            (horizontal?fx:fy)=along;
            if(need_jac) (horizontal?hxx:hyy)=times(inv3,2);
        } else {
            fx=dx*inv3; fy=dy*inv3;
            if(need_jac) {
                Interval inv5=inv3*inv2;
                hxx=(times(xx,2)-yy)*inv5;
                hyy=(times(yy,2)-xx)*inv5;
                hxy=times(dx*dy*inv5,3);
            }
        }
        for(int i=0;i<dim;++i) if(p.x[i] || p.y[i]) {
            int ci=p.x[i]?p.x[i]:p.y[i];
            out.force[i]=out.force[i]+times(p.x[i]?fx:fy,p.multiplicity*ci);
            if(!need_jac) continue;
            for(int j=i;j<dim;++j) if(p.x[j] || p.y[j]) {
                int cj=p.x[j]?p.x[j]:p.y[j];
                Interval h=p.x[i] && p.x[j]?hxx:(p.y[i] && p.y[j]?hyy:hxy);
                out.jac[i][j]=out.jac[i][j]+times(h,p.multiplicity*ci*cj);
            }
        }
    }
    for(int i=0;i<dim;++i) {
        out.f[i]=times(v[i],model.weights[i])-out.force[i];
        if(exclude && misses_zero(out.f[i])) out.excluded=true;
        for(int j=0;j<i;++j) out.jac[i][j]=out.jac[j][i];
    }
    if(exclude && empty(meet(inertia,potential))) out.excluded=true;
    return out;
}
#else
#include "body_equations.hpp"
#endif

bool invert(const Matrix& jac,Preconditioner& inverse) {
    double a[dim][2*dim]{};
    for(int i=0;i<dim;++i) {
        for(int j=0;j<dim;++j) a[i][j]=mid(jac[i][j]);
        a[i][dim+i]=1;
    }
    for(int i=0;i<dim;++i) {
        int k=i;
        for(int j=i+1;j<dim;++j) if(std::abs(a[j][i])>std::abs(a[k][i])) k=j;
        if(std::abs(a[k][i])<1e-12) return false;
        if(i!=k) for(int j=0;j<2*dim;++j) std::swap(a[k][j],a[i][j]);
        double pivot=a[i][i];
        for(double& val:a[i]) val/=pivot;
        for(k=0;k<dim;++k) if(k!=i) {
            double factor=a[k][i];
            for(int j=0;j<2*dim;++j) a[k][j]-=factor*a[i][j];
        }
    }
    for(int i=0;i<dim;++i) for(int j=0;j<dim;++j) inverse[i][j]=a[i][dim+j];
    return true;
}
struct Image { Box range; double norm=0; bool ok=false; };
Image newton_image(const Model& model,const Box& v,const Evaluation& enclosure) {
    Image result;
    if(!enclosure.smooth) return result;
    Box centre,delta;
    for(int i=0;i<dim;++i) {centre[i]=exact(mid(v[i]));delta[i]=v[i]-centre[i];}
    auto point=evaluate(model,centre,true,false);
    Preconditioner c{};
    if(!invert(point.jac,c)) return result;
    for(int i=0;i<dim;++i) {
        Interval k=centre[i];
        for(int j=0;j<dim;++j) k=k-times(point.f[j],c[i][j]);
        double row_sum=0;
        for(int j=0;j<dim;++j) {
            Interval t=exact(i==j?1:0);
            for(int a=0;a<dim;++a) t=t-times(enclosure.jac[a][j],c[i][a]);
            row_sum=up(row_sum+magnitude(t)); k=k+t*delta[j];
        }
        result.norm=std::max(result.norm,row_sum);
        result.range[i]=k;
    }
    result.ok=true;return result;
}
bool inside(const Box& inner,const Box& outer,bool strict=false) {
    for(int i=0;i<dim;++i) {
        if(strict ? (inner[i].lo<=outer[i].lo || inner[i].hi>=outer[i].hi)
                  : (inner[i].lo<outer[i].lo || inner[i].hi>outer[i].hi)) return false;
    }
    return true;
}
Box around(const Doubles& centre,double radius) {
    Box r;
    for(int i=0;i<dim;++i) r[i]={down(centre[i]-radius),up(centre[i]+radius)};
    return r;
}
struct Witness { int full_box; Box basin,tiny; };
Witness certify(const Model& model,int full_box,Doubles c) {
    for(int step=0;step<3;++step) {
        Box x;
        for(int i=0;i<dim;++i) x[i]=exact(c[i]);
        auto e=evaluate(model,x,true,false);
        auto image=newton_image(model,x,e);
        if(!image.ok) throw std::runtime_error("singular seed");
        for(int i=0;i<dim;++i) c[i]=mid(image.range[i]);
    }
    Witness w{full_box,{},around(c,std::ldexp(1.,-39))};
    auto image=newton_image(model,w.tiny,evaluate(model,w.tiny,true,false));
    if(!image.ok || image.norm>=1 || !inside(image.range,w.tiny,true)) throw std::runtime_error("tiny root box failed");
    for(double radius=.0625;radius>1e-7;radius*=.5) {
        w.basin=around(c,radius);
        image=newton_image(model,w.basin,evaluate(model,w.basin,true,false));
        if(image.ok && image.norm<1 && inside(image.range,w.basin,true) && inside(w.tiny,w.basin)) return w;
    }
    throw std::runtime_error("isolating box failed");
}

struct Cover {
    const Model& model;
    const std::vector<Witness>& roots;
    std::uint64_t nodes=0,splits=0,pruned=0,mapped=0,contractions=0,max_nodes=10000000;
    int depth=0;
    void visit(Box box,int level) {
        if(++nodes>max_nodes || level>170) throw std::runtime_error("cover incomplete");
        depth=std::max(depth,level);
        for(int pass=0;pass<8;++pass) {
            for(auto [a,b]:model.ordered) {
                box[a].hi=std::min(box[a].hi,box[b].hi);
                box[b].lo=std::max(box[b].lo,box[a].lo);
            }
            for(auto x:box) if(empty(x)) {++pruned;return;}
            for(const auto& w:roots) if(inside(box,w.basin)) {++mapped;return;}
            auto e=evaluate(model,box,true,true);
            if(e.excluded) {++pruned;return;}
            auto image=newton_image(model,box,e);
            double before=0,after=0;
            for(int i=0;i<dim;++i) {
                if(!std::isfinite(e.force[i].lo) || !std::isfinite(e.force[i].hi))
                    throw std::runtime_error("nonfinite force interval");
                if(image.ok && (!std::isfinite(image.range[i].lo) || !std::isfinite(image.range[i].hi)))
                    throw std::runtime_error("nonfinite mean-value enclosure");
                before+=box[i].hi-box[i].lo;
                box[i]=meet(box[i],times(e.force[i],1./model.weights[i]));
                if(image.ok) box[i]=meet(box[i],image.range[i]);
                if(empty(box[i])) {++pruned;return;}
                after+=box[i].hi-box[i].lo;
            }
            if(after>=.75*before) break;
            ++contractions;
        }
        for(const auto& w:roots) if(inside(box,w.basin)) {++mapped;return;}
        int axis=0;
        for(int i=1;i<dim;++i) if(box[i].hi-box[i].lo>box[axis].hi-box[axis].lo) axis=i;
        double cut=mid(box[axis]);
        if(!(box[axis].lo<cut && cut<box[axis].hi)) throw std::runtime_error("unresolved point");
        Box right=box;right[axis].lo=cut;box[axis].hi=cut;
        ++splits;
        visit(box,level+1);visit(right,level+1);
    }
};
int main(int argc,char** argv) try {
    if(!std::numeric_limits<double>::is_iec559) throw std::runtime_error("binary64 required");
#ifdef BODY_CHECK
    if(std::fesetround(FE_UPWARD)!=0) throw std::runtime_error("hardware upward rounding required");
    volatile double half_ulp=std::ldexp(1.,-53);
    Interval test=exact(1)+exact(half_ulp);
    if(test.lo!=1 || test.hi!=up(1)) throw std::runtime_error("directed rounding test failed");
#else
    if(std::fegetround()!=FE_TONEAREST) throw std::runtime_error("round-to-nearest required");
#endif
    if(argc<3) throw std::runtime_error("usage: cover centres.txt XXXY|XXYY|XXR|XYR|RR [node-limit]");
    std::string kind=argv[2];
    if(kind!="XXXY" && kind!="XXYY" && kind!="XXR" && kind!="XYR" && kind!="RR") throw std::runtime_error("unknown model");
    Model model(kind);
    std::ifstream input(argv[1]);
    if(!input) throw std::runtime_error("missing starting guesses");
    std::vector<Witness> witnesses;
    std::string label;int full_box;Doubles c;
    while(input>>label>>full_box>>c[0]>>c[1]>>c[2]>>c[3]) if(label==kind) {
        auto w=certify(model,full_box,c);
        for(auto x:w.tiny) if(x.lo<=0) throw std::runtime_error("root outside positive chamber");
        for(auto [a,b]:model.ordered) if(w.tiny[a].hi>=w.tiny[b].lo)
            throw std::runtime_error("root outside required order");
        for(const Witness& previous:witnesses) {
            bool separated=false;
            for(int i=0;i<dim;++i) separated|=empty(meet(w.basin[i],previous.basin[i]));
            if(!separated) throw std::runtime_error("overlapping isolating regions");
        }
        std::cout<<"root "<<kind<<" "<<full_box;
        for(auto x:w.tiny) std::cout<<" "<<std::hexfloat<<x.lo<<" "<<x.hi;
        std::cout<<std::defaultfloat<<"\n"; witnesses.push_back(w);
    }
    if(!input.eof()) throw std::runtime_error("bad starting-guess file");
    if(witnesses.empty()) throw std::runtime_error("missing witnesses");
    Cover proof{model,witnesses};
    proof.max_nodes=argc>3?std::stoull(argv[3]):10000000;
    Box domain;domain.fill({0,4.5});
    proof.visit(domain,0);
    if(proof.nodes!=2*proof.splits+1 || proof.pruned+proof.mapped!=proof.splits+1)
        throw std::runtime_error("inconsistent cover tree");
    std::cout<<"covered "<<kind<<" roots "<<witnesses.size()<<" nodes "<<proof.nodes<<" splits "<<proof.splits
             <<" excluded "<<proof.pruned<<" isolated "<<proof.mapped<<" contractions "<<proof.contractions<<" depth "<<proof.depth<<"\n";
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<"\n";return 1;
}
