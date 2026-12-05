#include "ctw_core.h"

namespace ctw {
CensorFit censor_fit(const Vec& X,const Vec& d,const Vec& grid,const Vec& risk,const Mat& Z,bool km,bool inference) {
    const std::size_t n=X.size(),K=grid.size(),p=Z.nc;
    require(d.size()==n&&risk.size()==n&&Z.nr==n,"Invalid censoring input dimensions.");
    CensorFit out;out.H.assign(K+1,0);out.jump.assign(K,0);
    out.jumpIF=Mat(n,inference?K:0);out.meanZ=Mat(p,inference?K:0);out.U=Mat(n,inference?p:0);out.info=Mat(inference?p:0,inference?p:0);
    Idx order(n);std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](std::size_t i,std::size_t j){return X[i]>X[j];});
    // Risk-set moments by a reverse sweep, avoiding three n-by-K matrices.
    std::size_t pos=0;double S0=0;
    Vec S1(p,0),denom(K,0),events(K,0);Mat S2(p,p);
    for(std::size_t i=0;i<n;++i) if(d[i]!=0) {
        auto j=std::lower_bound(grid.begin(),grid.end(),X[i]);require(j!=grid.end()&&*j==X[i],"Missing censoring event on grid.");
        events[j-grid.begin()]+=1;
    }
    for(std::size_t jj=K;jj>0;--jj) {
        std::size_t j=jj-1;
        while(pos<n&&X[order[pos]]>=grid[j]) {
            const auto i=order[pos++]; const double r=risk[i];S0+=r;
            if(inference&&p) for(std::size_t a=0;a<p;++a) {
                const double v=r*Z(i,a);S1[a]+=v;
                for(std::size_t b=0;b<p;++b) S2(a,b)+=v*Z(i,b);
            }
        }
        require(S0>0&&std::isfinite(S0),"Empty censoring risk set.");
        denom[j]=S0;out.jump[j]=events[j]/S0;
        if(km) require(out.jump[j]<1,"Kaplan-Meier censoring survival reaches zero.");
        if(inference&&p) {
            for(std::size_t a=0;a<p;++a) out.meanZ(a,j)=S1[a]/S0;
            for(std::size_t a=0;a<p;++a) for(std::size_t b=0;b<p;++b)
                out.info(a,b)+=(S2(a,b)-S1[a]*S1[b]/S0)*out.jump[j]/n;
        }
    }
    for(std::size_t j=0;j<K;++j) {
        out.H[j+1]=out.H[j]+(km?-std::log1p(-out.jump[j]):out.jump[j]);
        if(!inference) continue;
        const double scale=n/(denom[j]*(km?1-out.jump[j]:1));
        for(std::size_t i=0;i<n;++i) if(X[i]>=grid[j]) {
            const double M=(X[i]==grid[j]&&d[i]!=0?1:0)-risk[i]*out.jump[j];
            out.jumpIF(i,j)=M*scale;
        }
    }
    if(inference&&p) {
        // U_i = integral (Z_i - mean Z) dM_i. Compute the compensator
        // through each participant's observation time using prefix sums.
        Vec cumH(K+1,0);Mat cumZ(p,K+1);
        for(std::size_t j=0;j<K;++j) {
            cumH[j+1]=cumH[j]+out.jump[j];
            for(std::size_t a=0;a<p;++a) cumZ(a,j+1)=cumZ(a,j)+out.meanZ(a,j)*out.jump[j];
        }
        for(std::size_t i=0;i<n;++i) {
            const std::size_t j=std::upper_bound(grid.begin(),grid.end(),X[i])-grid.begin();
            for(std::size_t a=0;a<p;++a) {
                out.U(i,a)=-risk[i]*(Z(i,a)*cumH[j]-cumZ(a,j));
                if(d[i]!=0) out.U(i,a)+=Z(i,a)-out.meanZ(a,j-1);
            }
        }
    }
    return out;
}
} // namespace ctw
