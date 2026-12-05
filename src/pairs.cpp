#include "ctw_core.h"

namespace ctw {
namespace {
struct Group {
    double t=0; std::size_t wb=0,lb=0,le=0;
    std::array<std::size_t,2> idx{{0,0}};
    std::array<double,2> H{{0,0}}, mean{{0,0}};
};
struct Direction {
    std::size_t q=0,coord=0,wa=0,la=0;
    Idx win,lose;
    std::vector<Group> groups;
};
bool eligible(const Obs& o,std::size_t i,std::size_t q,bool ctw) {
    if(q==0) return true;
    if(!ctw&&o.u[i]<o.tau) return false;
    for(std::size_t r=0;r<q;++r) if(o.d(i,r)!=0) return false;
    return true;
}
std::vector<Direction> make_groups(const std::array<Obs,2>& obs,const std::array<Censor,2>& cs,bool ctw) {
    std::vector<Direction> dirs;
    for(std::size_t q=0;q<obs[0].Q();++q) for(std::size_t k=0;k<2;++k) {
        Direction d;d.q=q;d.coord=k;d.wa=1-k;d.la=k;
        const auto& w=obs[d.wa];const auto& l=obs[d.la];
        for(std::size_t i=0;i<w.n();++i) if(eligible(w,i,q,ctw)) d.win.push_back(i);
        for(std::size_t i=0;i<l.n();++i) if(eligible(l,i,q,ctw)&&l.d(i,q)!=0&&l.Y(i,q)<l.tau) d.lose.push_back(i);
        std::sort(d.win.begin(),d.win.end(),[&](std::size_t a,std::size_t b){return w.Y(a,q)<w.Y(b,q);});
        std::sort(d.lose.begin(),d.lose.end(),[&](std::size_t a,std::size_t b){return l.Y(a,q)<l.Y(b,q);});
        std::size_t wb=0,lb=0;
        while(lb<d.lose.size()) {
            const double t=l.Y(d.lose[lb],q);
            std::size_t le=lb+1;
            while(le<d.lose.size()&&l.Y(d.lose[le],q)==t) ++le;
            while(wb<d.win.size()&&w.Y(d.win[wb],q)<=t) ++wb;
            if(wb==d.win.size()) break;
            Group g;g.t=t;g.wb=wb;g.lb=lb;g.le=le;
            const double time=q>0&&!ctw?w.tau:t;
            for(std::size_t a=0;a<2;++a) {
                g.idx[a]=std::lower_bound(cs[a].grid.begin(),cs[a].grid.end(),time)-cs[a].grid.begin();
                g.H[a]=cs[a].H[g.idx[a]];
            }
            d.groups.push_back(g);lb=le;
        }
        if(!d.groups.empty()) dirs.push_back(std::move(d));
    }
    return dirs;
}
struct Role { const Idx* id; std::size_t from,to; bool event; };
Role role(const Direction& d,const Group& g,std::size_t a) {
    if(a==d.wa) return {&d.win,g.wb,d.win.size(),false};
    return {&d.lose,g.lb,g.le,true};
}
std::array<double,2> base_for(EventCache& ec,std::size_t q,double t) {
    if(ec.model.margin==MarginType::lognormal||ec.model.family==Family::independence) return {{0,0}};
    return ec.bas[q].ph(t);
}
// Accumulate participant factors and, optionally, gradients of their means.
// All pair contributions within one event-time group factor as v_i v_j.
Vec role_values(const Obs& o,const Censor& c,EventCache& ec,const Direction& d,const Group& g,std::size_t a,bool use_ctw,double limit,double& mean) {
    const auto r=role(d,g,a);Vec v(r.to-r.from);mean=0;
    const bool tie=use_ctw&&d.q>0;
    std::array<double,2> base{{0,0}};
    if(tie) base=base_for(ec,d.q,g.t);
    for(std::size_t k=r.from;k<r.to;++k) {
        const std::size_t i=(*r.id)[k];
        double z=std::exp(std::min(g.H[a]*c.risk[i],limit));
        require(std::isfinite(z),"Nonfinite censoring weight. Check positivity.");
        if(tie&&o.u[i]<o.tau) z*=ec.tie(i,d.q,g.t,r.event,base);
        v[k-r.from]=z;mean+=z;
    }
    mean/=o.n();return v;
}
void add_role(const Obs& o,const Censor& c,const Direction& d,const Group& g,std::size_t a,const Vec& v,Mat& pr,PairGrad& cg,double limit,bool inference) {
    const auto r=role(d,g,a);const double other=g.mean[1-a];const std::size_t k=d.coord;
    double sumH=0;
    for(std::size_t j=r.from;j<r.to;++j) {
        const std::size_t i=(*r.id)[j];const double z=v[j-r.from]*other;
        pr(i,k)+=z;
        if(inference&&(g.H[a]*c.risk[i]<limit||std::isinf(limit))) {
            const double dz=z*c.risk[i]/o.n();sumH+=dz;
            for(std::size_t b=0;b<c.p;++b) cg.beta(b,k)+=g.H[a]*dz*c.Z(i,b);
        }
    }
    if(inference) cg.H(g.idx[a],k)+=sumH;
}
// Finite-difference gradient of the entire U-statistic mean. Only the arm
// being perturbed is re-evaluated; opposite-arm means and pair group indices
// are cached. Terms that cannot depend on a given parameter are skipped.
Mat event_gradient(const Obs& o,const Censor& c,const Model& model,const std::vector<Direction>& dirs,std::size_t a,double limit,double step) {
    Mat ans(2,model.par.size());
    for(std::size_t j=0;j<model.par.size();++j) {
        const double s=step*std::max(1.0,std::abs(model.par[j]));
        Model plus=model,minus=model;plus.par[j]+=s;minus.par[j]-=s;
        EventCache p(plus,o,true),m(minus,o,true);
        const std::size_t margin=j/model.k;
        const bool dependence=j>=model.Q*model.k;
        for(const auto& d:dirs) {
            if(d.q==0||(!dependence&&d.q<margin)) continue;
            if(model.family==Family::independence&&!dependence&&d.q==margin) continue;
            for(const auto& g:d.groups) {
                const auto r=role(d,g,a);
                const auto bp=base_for(p,d.q,g.t),bm=base_for(m,d.q,g.t);
                double diff=0;
                for(std::size_t k=r.from;k<r.to;++k) {
                    const std::size_t i=(*r.id)[k];
                    if(o.u[i]>=o.tau) continue; // verified tie => derivative zero
                    const double w=std::exp(std::min(g.H[a]*c.risk[i],limit));
                    diff+=w*(p.tie(i,d.q,g.t,r.event,bp)-m.tie(i,d.q,g.t,r.event,bm));
                }
                ans(d.coord,j)+=g.mean[1-a]*diff/(o.n()*2*s);
            }
        }
    }
    for(double v:ans.x) require(std::isfinite(v),"Nonfinite event-model pair derivative.");
    return ans;
}
} // anonymous namespace
PairResult pairs(const std::array<Obs,2>& obs,const std::array<Censor,2>& cs,const std::array<Model,2>& models,bool use_ctw,double eps,bool inference,double step) {
    require(obs[0].Q()==obs[1].Q()&&obs[0].tau==obs[1].tau,"Inconsistent endpoint hierarchies or restriction times.");
    const std::size_t Q=obs[0].Q();
    const bool fit_event=use_ctw&&Q>1;
    const double limit=eps>0?-std::log(eps):std::numeric_limits<double>::infinity();
    PairResult out;out.pi.assign(2,0);out.component=Mat(Q,2);
    std::array<EventCache,2> ec;
    for(std::size_t a=0;a<2;++a) {
        require(obs[a].n()>0&&cs[a].risk.size()==obs[a].n()&&cs[a].H.size()==cs[a].grid.size()+1,"Invalid pair/censor dimensions.");
        out.xi[a]=Mat(obs[a].n(),2);out.cg[a].H=Mat(cs[a].H.size(),2);out.cg[a].beta=Mat(cs[a].p,2);
        if(fit_event) ec[a]=EventCache(models[a],obs[a],true);
    }
    auto dirs=make_groups(obs,cs,use_ctw);
    for(auto& d:dirs) for(auto& g:d.groups) {
        auto v0=role_values(obs[0],cs[0],ec[0],d,g,0,use_ctw,limit,g.mean[0]);
        auto v1=role_values(obs[1],cs[1],ec[1],d,g,1,use_ctw,limit,g.mean[1]);
        out.component(d.q,d.coord)+=g.mean[0]*g.mean[1];
        add_role(obs[0],cs[0],d,g,0,v0,out.xi[0],out.cg[0],limit,inference);
        add_role(obs[1],cs[1],d,g,1,v1,out.xi[1],out.cg[1],limit,inference);
    }
    for(std::size_t k=0;k<2;++k) {
        for(std::size_t q=0;q<Q;++q) out.pi[k]+=out.component(q,k);
        for(std::size_t a=0;a<2;++a) for(std::size_t i=0;i<obs[a].n();++i) out.xi[a](i,k)-=out.pi[k];
    }
    for(std::size_t a=0;a<2;++a) {
        out.event_grad[a]=Mat(2,0);
        if(fit_event&&inference) out.event_grad[a]=event_gradient(obs[a],cs[a],models[a],dirs,a,limit,step);
    }
    return out;
}
} // namespace ctw
