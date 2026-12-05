#include "ctw_core.h"

namespace ctw {
Family family_from_string(const std::string& s) {
    if(s=="independence") return Family::independence;
    if(s=="gumbel") return Family::gumbel;
    if(s=="clayton") return Family::clayton;
    if(s=="frank") return Family::frank;
    if(s=="joe") return Family::joe;
    if(s=="plackett") return Family::plackett;
    throw std::runtime_error("Unsupported copula: "+s);
}
MarginType margin_from_string(const std::string& s) {
    if(s=="weibull") return MarginType::weibull;
    if(s=="exponential") return MarginType::exponential;
    if(s=="lognormal") return MarginType::lognormal;
    if(s=="piecewise") return MarginType::piecewise;
    if(s=="semiparametric") return MarginType::sieve;
    throw std::runtime_error("Unsupported margin: "+s);
}
Copula::Copula(Family f,double p,std::size_t Q):family(f),theta(p),a(1/p),coef(Q+1) {
    if(f==Family::independence) return;
    require(std::isfinite(p)&&p>0,"Invalid copula parameter.");
    if(f==Family::gumbel||f==Family::joe) require(p>=1,"Invalid Gumbel or Joe parameter.");
    if(f==Family::plackett) require(Q==2,"Plackett is bivariate.");
    coef[0]={1.0};
    if(f==Family::gumbel||f==Family::joe) {
        for(std::size_t j=1;j<=Q;++j) {
            Vec v(j+1,0.0); const auto& old=coef[j-1];
            for(std::size_t k=0;k<j;++k) {
                v[k]+=(f==Family::gumbel?static_cast<double>(j-1)-k*a:static_cast<double>(k))*old[k];
                v[k+1]+=(f==Family::gumbel?a:1.0)*old[k];
            }
            coef[j]=v;
        }
        if(f==Family::joe) for(std::size_t j=1;j<=Q;++j) {
            double c=a;
            for(std::size_t k=1;k<=j;++k) {coef[j][k]*=c;c*=k-a;}
        }
    } else if(f==Family::frank) {
        // m differentiated coordinates use Eulerian polynomial A_(m-1).
        if(Q>=1) coef[1]={1.0};
        if(Q>=2) coef[2]={1.0};
        for(std::size_t m=3;m<=Q;++m) {
            const auto& old=coef[m-1]; std::size_t j=m-1;
            Vec v(j,0.0);
            for(std::size_t k=0;k<j;++k) {
                if(k<old.size()) v[k]+=(k+1)*old[k];
                if(k>0) v[k]+=(j-k)*old[k-1];
            }
            coef[m]=v;
        }
    }
    // Store positive polynomial coefficients on the log scale.
    if(f==Family::gumbel||f==Family::joe||f==Family::frank)
        for(auto& v:coef) for(double& x:v) x=x>0?std::log(x):NEG_INF;
}
double Copula::log_partial(const double* h,const unsigned char* d,std::size_t q) const {
    std::size_t m=0; double indep=0;
    for(std::size_t r=0;r<q;++r) {
        require(std::isfinite(h[r])&&h[r]>0,"Survival arguments must be interior.");
        if(d[r]) ++m; else indep-=h[r];
    }
    if(family==Family::independence||q==1) return indep;
    if(family==Family::plackett) {
        require(q==2,"Plackett is bivariate.");
        const double u=std::exp(-h[0]),v=std::exp(-h[1]),k=theta-1;
        const double B=1+k*(u+v),D=B*B-4*theta*k*u*v,root=std::sqrt(D);
        if(m==0) return std::log(2*theta)-h[0]-h[1]-std::log(B+root);
        if(m==2) return std::log(theta)+std::log1p(k*(u+v-2*u*v))-1.5*std::log(D);
        const double other=d[0]?v:u,ho=d[0]?h[1]:h[0],z=B-2*theta*other;
        if(z>=0) return std::log(2*theta)-ho+log1mexp(-ho)-std::log(root)-std::log(root+z);
        return std::log((1-z/root)/2);
    }
    double b=NEG_INF,lp=0;
    const double ltheta=std::log(theta);
    if(family==Family::gumbel) {
        for(std::size_t r=0;r<q;++r) {double lh=std::log(h[r]);b=logadd(b,theta*lh);if(d[r]) lp+=ltheta+(theta-1)*lh+h[r];}
        double ans=-std::exp(a*b);
        if(m) {
            double pol=NEG_INF;
            for(std::size_t k=0;k<=m;++k) if(coef[m][k]!=NEG_INF) pol=logadd(pol,coef[m][k]+(k*a-m)*b);
            ans+=pol;
        }
        return ans+lp;
    }
    if(family==Family::clayton) {
        for(std::size_t r=0;r<q;++r) {b=logadd(b,theta*h[r]);if(d[r])lp+=ltheta+(theta+1)*h[r];}
        b+=std::log1p(-(static_cast<double>(q)-1)*std::exp(-b));
        return -(a+m)*b+std::lgamma(a+m)-std::lgamma(a)+lp;
    }
    double lz=0;
    if(family==Family::frank) {
        const double lA=log1mexp(-theta);
        for(std::size_t r=0;r<q;++r) {
            const double x=std::exp(-h[r]);
            const double lv=ltheta-h[r]<-35?ltheta-h[r]:log1mexp(-theta*x);
            lz+=lv;if(d[r])lp+=ltheta-theta*x-lv;
        }
        lz-=(q-1)*lA;
        if(m==0) return (lz<-35?lz:std::log(-log1mexp(lz)))-ltheta;
        double pol=NEG_INF;
        for(std::size_t k=0;k<coef[m].size();++k) if(coef[m][k]!=NEG_INF) pol=logadd(pol,coef[m][k]+k*lz);
        return lz+pol-m*log1mexp(lz)-ltheta+lp;
    }
    // Joe copula.
    for(std::size_t r=0;r<q;++r) {
        const double lx=log1mexp(-h[r]);
        const double lv=h[r]>35?ltheta-h[r]:log1mexp(theta*lx);
        lz+=lv;if(d[r]) lp+=ltheta+(theta-1)*lx-lv;
    }
    if(m==0) return lz<-35?std::log(a)+lz:log1mexp(a*log1mexp(lz));
    const double l1z=log1mexp(lz);
    double pol=NEG_INF;
    for(std::size_t k=1;k<=m;++k) if(coef[m][k]!=NEG_INF) pol=logadd(pol,coef[m][k]+k*lz+(a-k)*l1z);
    return pol+lp;
}
static double exp_integral(double x) {
    return std::abs(x)<1e-5?1+x/2+x*x/6+x*x*x/24:std::expm1(x)/x;
}
Baseline::Baseline(MarginType mt,Vec params,const Vec& cuts,double time_scale):type(mt),b(std::move(params)),scale(time_scale) {
    require(scale>0&&std::isfinite(scale),"Invalid fitting horizon.");
    if(type!=MarginType::piecewise&&type!=MarginType::sieve) return;
    knots.push_back(0);
    for(double t:cuts) knots.push_back(t/scale);
    if(type==MarginType::sieve) knots.push_back(1);
    require(knots.size()==b.size(),"Invalid baseline parameter count.");
    cum.assign(b.size(),0);
    for(std::size_t j=0;j+1<knots.size();++j) {
        const double w=knots[j+1]-knots[j];require(w>0,"Invalid baseline knots.");
        cum[j+1]=cum[j]+w*std::exp(b[j])*(type==MarginType::sieve?exp_integral(b[j+1]-b[j]):1.0);
    }
}
std::array<double,2> Baseline::ph(double t) const {
    const double x=t/scale;
    require(t>0&&std::isfinite(t),"Invalid time for event-margin evaluation.");
    if(type==MarginType::weibull||type==MarginType::exponential) {
        const double lr=type==MarginType::weibull?b[1]:0;
        const double rho=std::exp(lr),lh=b[0]+rho*std::log(x);
        return {{std::exp(lh),lr+lh-std::log(x)}};
    }
    if(type==MarginType::piecewise) {
        // Left interval at a cut, matching the R reference's strict t > cut.
        const std::size_t j=std::lower_bound(knots.begin()+1,knots.end(),x)-knots.begin()-1;
        return {{cum[j]+(x-knots[j])*std::exp(b[j]),b[j]}};
    }
    require(type==MarginType::sieve,"PH baseline requested for a log-normal margin.");
    require(x<=1+1e-12,"Spline evaluation beyond fitting horizon.");
    const double y=std::min(x,1.0);
    std::size_t j=std::upper_bound(knots.begin(),knots.end(),y)-knots.begin()-1;
    j=std::min(j,b.size()-2);
    const double w=knots[j+1]-knots[j],u=(y-knots[j])/w,z=u*(b[j+1]-b[j]);
    return {{cum[j]+w*u*std::exp(b[j])*exp_integral(z),b[j]+z}};
}
std::array<double,2> Baseline::eval(double t,double eta) const {
    if(type==MarginType::lognormal) {
        require(t>0&&std::isfinite(t),"Invalid time for log-normal margin.");
        const double sd=std::exp(b[1]),z=(std::log(t/scale)-b[0]-eta)/sd;
        const double h=std::max(-normal_logsurv(z),std::numeric_limits<double>::min());
        return {{h,-0.5*z*z-0.5*LOG2PI-b[1]-std::log(t)}};
    }
    auto v=ph(t);
    double h=v[0]*std::exp(eta);
    // The reference Weibull code evaluates exp(log H + eta) directly.
    if(type==MarginType::weibull||type==MarginType::exponential) {
        const double rho=type==MarginType::weibull?std::exp(b[1]):1;
        h=std::exp(b[0]+rho*std::log(t/scale)+eta);
    }
    return {{h,v[1]+eta-h-std::log(scale)}};
}
Model::Model(MarginType m,Family f,Vec b,Vec c,double s,std::size_t q,std::size_t p_):margin(m),family(f),par(std::move(b)),cuts(std::move(c)),scale(s),Q(q),p(p_) {
    k=p+(m==MarginType::weibull||m==MarginType::lognormal?2:(m==MarginType::exponential?1:(m==MarginType::piecewise?cuts.size()+1:cuts.size()+2)));
    require(par.size()==Q*k+(family!=Family::independence),"Invalid joint parameter count.");
}
double Model::theta() const {
    if(family==Family::independence) return 1;
    return std::exp(par.back())+((family==Family::gumbel||family==Family::joe)?1:0);
}
EventCache::EventCache(const Model& m,const Obs& o,bool for_pairs):model(m),cop(m.family,m.theta(),m.Q),eta(o.n(),o.Q()),h0(o.Q()),h1(o.Q()),d(o.Q(),0) {
    require(m.Q==o.Q()&&m.p==o.Z.nc,"Model and observation dimensions differ.");
    const std::size_t nb=m.k-m.p;
    for(std::size_t q=0;q<o.Q();++q) {
        const auto first=m.par.begin()+q*m.k;
        bas.emplace_back(m.margin,Vec(first,first+nb),m.cuts,m.scale);
        for(std::size_t j=0;j<m.p;++j) for(std::size_t i=0;i<o.n();++i) eta(i,q)+=o.Z(i,j)*m.par[q*m.k+nb+j];
    }
    if(!for_pairs) return;
    hu=ht=pu=pt=Mat(o.n(),o.Q());
    for(std::size_t i=0;i<o.n();++i) {
        // A fully observed higher-priority tie is exactly one. Once a
        // higher-priority event is observed, no later component is eligible.
        if(o.u[i]>=o.tau) continue;
        double p0=NEG_INF,p1=NEG_INF;
        for(std::size_t q=0;q+1<o.Q();++q) {
            if(o.d(i,q)!=0) break;
            hu(i,q)=bas[q].eval(o.u[i],eta(i,q))[0];
            ht(i,q)=bas[q].eval(o.tau,eta(i,q))[0];
            if(m.family==Family::gumbel) {
                require(hu(i,q)>0&&ht(i,q)>0&&std::isfinite(ht(i,q)),"Invalid cumulative event hazard.");
                p0=logadd(p0,cop.theta*std::log(hu(i,q)));p1=logadd(p1,cop.theta*std::log(ht(i,q)));
                pu(i,q+1)=p0;pt(i,q+1)=p1;
            }
        }
    }
}
double EventCache::tie(std::size_t i,std::size_t q,double t,bool event,const std::array<double,2>& base) {
    // q is zero-based. Current-component marginal density cancels.
    if(q==0) return 1;
    double lw=0;
    if(model.family==Family::independence) {
        for(std::size_t r=0;r<q;++r) {
            require(hu(i,r)>0&&ht(i,r)>0&&std::isfinite(hu(i,r))&&std::isfinite(ht(i,r)),"Invalid cumulative event hazard.");
            lw+=hu(i,r)-ht(i,r);
        }
    } else {
        double h=model.margin==MarginType::lognormal?bas[q].eval(t,eta(i,q))[0]:base[0]*std::exp(eta(i,q));
        // Recombine on the log scale when intermediate PH factors overflow
        // or underflow, rather than changing the fitted model.
        if(!(h>0&&std::isfinite(h))) h=bas[q].eval(t,eta(i,q))[0];
        require(h>0&&std::isfinite(h),"Invalid cumulative event hazard.");
        if(model.family==Family::gumbel) {
            const double z=cop.theta*std::log(h);
            const double b0=logadd(pu(i,q),z),b1=logadd(pt(i,q),z);
            lw=std::exp(cop.a*b0)-std::exp(cop.a*b1);
            if(event) lw+=(cop.a-1)*(b1-b0);
        } else {
            for(std::size_t r=0;r<q;++r) {h0[r]=hu(i,r);h1[r]=ht(i,r);d[r]=0;}
            h0[q]=h1[q]=h;d[q]=event?1:0;
            lw=cop.log_partial(h1.data(),d.data(),q+1)-cop.log_partial(h0.data(),d.data(),q+1);
        }
    }
    require(std::isfinite(lw)&&lw<=1e-7,"Invalid conditional tie probability in joint model.");
    return std::exp(std::min(0.0,lw));
}
Vec loglik(const Model& m,const Obs& o) {
    EventCache c(m,o,false);
    Vec out(o.n());
    for(std::size_t i=0;i<o.n();++i) {
        double logf=0;
        for(std::size_t q=0;q<o.Q();++q) {
            auto v=c.bas[q].eval(o.Y(i,q),c.eta(i,q)); c.h0[q]=v[0];c.d[q]=o.d(i,q)!=0;
            if(c.d[q]) logf+=v[1];
        }
        out[i]=c.cop.log_partial(c.h0.data(),c.d.data(),o.Q())+logf;
    }
    return out;
}
Mat event_score(const Model& m,const Obs& o,double step) {
    Mat ans(o.n(),m.par.size());
    for(std::size_t j=0;j<m.par.size();++j) {
        Model plus=m,minus=m;double s=step*std::max(1.0,std::abs(m.par[j]));
        plus.par[j]+=s;minus.par[j]-=s;
        auto a=loglik(plus,o),b=loglik(minus,o);
        for(std::size_t i=0;i<o.n();++i) {ans(i,j)=(a[i]-b[i])/(2*s);require(std::isfinite(ans(i,j)),"Nonfinite event score.");}
    }
    return ans;
}
} // namespace ctw
