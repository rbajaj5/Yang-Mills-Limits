// Link Langevin pilot for SU(2) in the metric 2 Tr(X*Y), tau = 8.
// Independent chains run in parallel. Output is one row per replica.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
using std::vector;
#ifndef OUTPUT_HZ
#define OUTPUT_HZ 64
#endif
constexpr double pi=3.14159265358979323846;
constexpr double mu=.4855092691277426; // checked independently by su_checks.py

struct Vec {
    double x=0,y=0,z=0;
    Vec operator+(Vec b)const{return {x+b.x,y+b.y,z+b.z};}
    Vec operator-(Vec b)const{return {x-b.x,y-b.y,z-b.z};}
    Vec operator*(double s)const{return {x*s,y*s,z*s};}
    double dot(Vec b)const{return x*b.x+y*b.y+z*b.z;}
    Vec cross(Vec b)const{return {y*b.z-z*b.y,z*b.x-x*b.z,x*b.y-y*b.x};}
    double norm2()const{return dot(*this);}
};
struct Q {
    double a=1; Vec b{};
    Q inv()const{return {a,b*(-1)};}
    Q operator*(Q r)const{return {a*r.a-b.dot(r.b),r.b*a+b*r.a+b.cross(r.b)};}
    Q unit()const{double c=1/std::sqrt(a*a+b.norm2());return {a*c,b*c};}
};
Q qexp(Vec v){
    double r=std::sqrt(v.norm2());
    return {std::cos(r),v*(r>0?std::sin(r)/r:1)};
}

struct Kernel {double logp,slope;};
// Nearest-image heat kernel. Include the reflected image close to the cut.
// Slope is d log p / d cos(theta). m >= 4, delta <= 1/2.
Kernel kernel(double x,double delta){
    x=std::clamp(x,-1.,1.);
    double t=std::acos(x);
    if(t<1e-4) return {t*t*(1./6-2/delta),4/delta-1./3};
    // Stable limiting formula near the antipode.
    if(pi-t<1e-6){
        double a=4*pi/delta,b=pi*a-1,y=pi-t;
        double c=(pi*a*a*a/6-a*a/2)/b-2/delta+1./6;
        return {std::log(2*b)-2*pi*pi/delta+c*y*y,2*c};
    }
    double s=std::sqrt((1-x)*(1+x));
    double lp=std::log(t/s)-2*t*t/delta;
    double d=4*t/delta-1/t+x/s;
    if(t>pi/2){
        double r=(2*pi-t)/t*std::exp(-8*pi*(pi-t)/delta);
        lp+=std::log1p(-r);
        d+=r/(1-r)*(8*pi/delta-1/t-1/(2*pi-t));
    }
    return {lp,d/s};
}
struct Face {int a,b,c,d;};
struct Torus {
    int m,n;
    double delta;
    vector<Face> faces,loops;
    int edge(int x,int y,int k){return 2*((y%m)*m+x%m)+k;}
    Torus(int size):m(size),n(m*m),delta(8./n){
        for(int y=0;y<m;y++)for(int x=0;x<m;x++)for(int l:{1,m/2})
            (l==1?faces:loops).push_back({edge(x,y,0),edge(x+l,y,1),
                                          edge(x,y+l,0),edge(x,y,1)});
    }
    double density(const vector<Q>& u,vector<Vec>& grad)const{
        std::fill(grad.begin(),grad.end(),Vec{});
        double logp=0;
        for(auto f:faces){
            Q a=u[f.a],b=u[f.b],c=u[f.c].inv(),d=u[f.d].inv();
            Q ab=a*b,cd=c*d,abc=ab*c,p=ab*cd;
            auto w=kernel(p.a,delta);
            logp+=w.logp;
            Vec v=p.b*w.slope;
            grad[f.a]=grad[f.a]-v;
            grad[f.b]=grad[f.b]-(b*cd*a).b*w.slope;
            grad[f.c]=grad[f.c]+(d*abc).b*w.slope;
            grad[f.d]=grad[f.d]+v;
        }
        return logp;
    }
    void measure(const vector<Q>& u,vector<Q>& line,double* out)const{
        for(int i=0;i<2*n;i++){
            int step=(i%2?2*m:2),j=i; Q z;
            for(int l=0;l<m/2;l++){
                z=z*u[j];
                j+=step;
                if(step==2 && j%(2*m)==0)j-=2*m;
                if(j>=2*n) j-=2*n;
            }
            line[i]=z;
        }
        int i=0;
        for(auto f:loops)
            out[i++]=(line[f.a]*line[f.b]*line[f.c].inv()*line[f.d].inv()).a-mu;
    }
};
struct Chain {
    const Torus &t;
    double dt,lp;
    vector<Q> u,v;
    vector<Vec> g,gnew,move;
    std::mt19937_64 rng;
    std::normal_distribution<double> normal;
    std::uniform_real_distribution<double> uniform;
    Chain(const Torus& torus,double dt_,uint64_t seed,bool hot):
        t(torus),dt(dt_),u(2*t.n),v(u),g(u.size()),gnew(g),move(g),rng(seed){
        if(hot)for(Q& q:u)q=Q{normal(rng),{normal(rng),normal(rng),normal(rng)}}.unit();
        lp=t.density(u,g);
    }
    bool advance(){
        const double drift=dt/4,noise=std::sqrt(dt/2);
        for(size_t j=0;j<u.size();j++){
            Vec z{normal(rng),normal(rng),normal(rng)};
            move[j]=g[j]*drift+z*noise;
            if(move[j].norm2()>=pi*pi)return false;
            v[j]=(qexp(move[j])*u[j]).unit();
        }
        double next=t.density(v,gnew), da=0;
        for(size_t j=0;j<u.size();j++)
            da+=(move[j]-g[j]*drift).norm2()-(move[j]+gnew[j]*drift).norm2();
        // The exponential-map Jacobians cancel for the two opposite moves.
        if(std::isfinite(next) && std::log(uniform(rng))<next-lp+da/dt){
            lp=next; u.swap(v);g.swap(gnew);return true;
        }
        return false;
    }
};
void check(const Torus& t){
    Chain c(t,.001,101,true);
    vector<Vec> g(c.g.size());
    double worst=0;
    for(size_t i=0;i<c.u.size();i++)for(Vec e:{Vec{1,0,0},Vec{0,1,0},Vec{0,0,1}}){
        Q orig=c.u[i]; double eps=1e-5;
        c.u[i]=qexp(e*eps)*orig; double p=t.density(c.u,g);
        c.u[i]=qexp(e*(-eps))*orig; double q=t.density(c.u,g);
        c.u[i]=orig;
        worst=std::max(worst,std::abs((p-q)/(2*eps)-e.dot(c.g[i])));
    }
    std::cerr<<"m="<<t.m<<" max gradient discrepancy "<<worst<<"\n";
    if(!(worst<1e-5))throw std::runtime_error("gradient error");
}
vector<double> run(const Torus& t,int denom,int burn,int length,uint64_t seed,bool hot){
    constexpr int sample_rate=OUTPUT_HZ;
    int stride=denom/sample_rate, frames=length*sample_rate, n=t.n;
    Chain c(t,1./denom,seed,hot);
    for(int j=0;j<burn*denom;j++)c.advance();
    int accepted=0;
    vector<double> w(n*frames),adj(n);vector<Q> line(2*n);
    double sum=0,diffs=0;
    for(int i=0;i<frames;i++){
        double* x=w.data()+i*n;
        t.measure(c.u,line,x);
        for(int j=0;j<stride;j++){
            accepted+=c.advance();
            if(j==0){
                t.measure(c.u,line,adj.data());
                for(int k=0;k<n;k++){
                    sum+=x[k];double diff=x[k]-adj[k];diffs+=diff*diff;
                }
            }
        }
    }
    vector<double> row{double(accepted)/(frames*stride),mu+sum/(frames*n),
                       .5*denom*diffs/(frames*n)};
    for(int lag=0;lag<=sample_rate*3/2;lag++){
        double dot=0;
        const int count=n*(frames-lag);
        #pragma omp simd reduction(+:dot)
        for(int i=0;i<count;i++)dot+=w[i]*w[i+n*lag];
        row.push_back(dot/count);
    }
    return row;
}
int main(int argc,char**argv){
    if(argc!=7){std::cerr<<"usage: su2 m inv_dt burn duration replicas seed\n";return 1;}
    int m=std::stoi(argv[1]),d=std::stoi(argv[2]),burn=std::stoi(argv[3]);
    int length=std::stoi(argv[4]),r=std::stoi(argv[5]);uint64_t seed=std::stoull(argv[6]);
    if(m<4||m%2||d<OUTPUT_HZ||d%OUTPUT_HZ||burn<0||length<2||r<1)return 2;
    Torus t(m);check(t);
    vector<vector<double>> data(r);
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<r;i++)data[i]=run(t,d,burn,length,seed+i,i%2);
    std::cout<<std::setprecision(12);
    for(const auto& row:data){
        for(size_t k=0;k<row.size();k++){
            if(k)std::cout<<'\t';
            std::cout<<row[k];
        }
        std::cout<<"\n";
    }
}
