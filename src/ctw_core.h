#ifndef WINIPCW_CTW_CORE_H
#define WINIPCW_CTW_CORE_H

// R-independent numerical core. Column-major matrices match R storage.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ctw {
using Vec = std::vector<double>;
using Idx = std::vector<std::size_t>;
constexpr double LOG2 = 0.693147180559945309417232121458;
constexpr double LOG2PI = 1.837877066409345483560659472811;
constexpr double NEG_INF = -std::numeric_limits<double>::infinity();
struct Mat {
    std::size_t nr=0, nc=0;
    Vec x;
    Mat() = default;
    Mat(std::size_t n, std::size_t p): nr(n), nc(p), x(n*p,0.0) {}
    double& operator()(std::size_t i,std::size_t j) {return x[i+nr*j];}
    double operator()(std::size_t i,std::size_t j) const {return x[i+nr*j];}
};
inline void require(bool b,const char* msg) {if(!b) throw std::runtime_error(msg);}
inline double logadd(double a,double b) {
    if(a==NEG_INF) return b;
    if(b==NEG_INF) return a;
    const double m=std::max(a,b);
    return m+std::log1p(std::exp(std::min(a,b)-m));
}
inline double log1mexp(double x) {
    return x < -LOG2 ? std::log1p(-std::exp(x)) : std::log(-std::expm1(x));
}
// Stable normal log-survival, including tails where erfc underflows.
inline double normal_logsurv(double z) {
    const double root2=std::sqrt(2.0);
    if(z<=0) return std::log1p(-0.5*std::erfc(-z/root2));
    if(z<26) return std::log(0.5*std::erfc(z/root2));
    const double a=1/(z*z);
    double s=1, term=1;
    for(int k=1;k<=12;++k) {term*=-(2*k-1)*a; s+=term; if(std::abs(term)<1e-17) break;}
    return -0.5*z*z-std::log(z)-0.5*LOG2PI+std::log(s);
}

enum class Family { independence,gumbel,clayton,frank,joe,plackett };
enum class MarginType { weibull,exponential,lognormal,piecewise,sieve };
Family family_from_string(const std::string& s);
MarginType margin_from_string(const std::string& s);
struct Copula {
    Family family=Family::independence;
    double theta=1, a=1;
    std::vector<Vec> coef;
    Copula() = default;
    Copula(Family f,double p,std::size_t Q);
    // First q entries; d=0/1 indicates which survival arguments are differentiated.
    double log_partial(const double* h,const unsigned char* d,std::size_t q) const;
};
struct Baseline {
    MarginType type=MarginType::exponential;
    Vec b, knots, cum;
    double scale=1;
    Baseline()=default;
    Baseline(MarginType mt,Vec params,const Vec& cuts,double time_scale);
    // Baseline cumulative hazard and log hazard on the normalized time scale.
    std::array<double,2> ph(double t) const;
    // Returns cumulative hazard and log event-time density in original units.
    std::array<double,2> eval(double t,double eta) const;
};
struct Obs {Mat Y,d,Z; Vec u; double tau=0; std::size_t n() const {return Y.nr;} std::size_t Q() const {return Y.nc;}};
struct Model {
    MarginType margin=MarginType::exponential;
    Family family=Family::independence;
    Vec par,cuts; double scale=1;
    std::size_t Q=0,p=0,k=0;
    Model()=default;
    Model(MarginType m,Family f,Vec b,Vec c,double s,std::size_t q,std::size_t p_);
    double theta() const;
};
struct EventCache {
    Model model;
    Copula cop;
    std::vector<Baseline> bas;
    Mat eta, hu, ht, pu, pt;
    Vec h0,h1;
    std::vector<unsigned char> d;
    EventCache()=default;
    EventCache(const Model& m,const Obs& o,bool for_pairs);
    double tie(std::size_t i,std::size_t q,double t,bool event,const std::array<double,2>& base);
};
Vec loglik(const Model& m,const Obs& o);
Mat event_score(const Model& m,const Obs& o,double step);
struct Censor { Vec grid,H,risk; Mat Z; std::size_t p=0; };
struct CensorFit { Vec H; Mat jumpIF,meanZ,U,info; Vec jump; };
CensorFit censor_fit(const Vec& X,const Vec& d,const Vec& grid,const Vec& risk,const Mat& Z,bool km,bool inference);
struct PairGrad { Mat H,beta; };
struct PairResult { Vec pi; Mat component; std::array<Mat,2> xi; std::array<PairGrad,2> cg; std::array<Mat,2> event_grad; };
PairResult pairs(const std::array<Obs,2>& obs,const std::array<Censor,2>& censor,const std::array<Model,2>& event,bool use_ctw,double eps,bool inference,double step);
} // namespace ctw
#endif
