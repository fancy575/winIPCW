// Native R interface: registered .Call routines, no extra R dependencies.
#include "ctw_core.h"
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <cstring>
#include <climits>
#include <initializer_list>

namespace {
using namespace ctw;
SEXP get(SEXP x,const char* key) {
    SEXP nm=Rf_getAttrib(x,R_NamesSymbol);
    for(R_xlen_t i=0;i<XLENGTH(x);++i)
        if(std::strcmp(CHAR(STRING_ELT(nm,i)),key)==0) return VECTOR_ELT(x,i);
    throw std::runtime_error(std::string("Missing internal field: ")+key);
}
double number(SEXP x,R_xlen_t i) {
    if(TYPEOF(x)==REALSXP) return REAL(x)[i];
    if(TYPEOF(x)==INTSXP) return INTEGER(x)[i];
    if(TYPEOF(x)==LGLSXP) return LOGICAL(x)[i];
    throw std::runtime_error("Expected a numeric R object.");
}
Vec vec(SEXP x) {
    Vec z(XLENGTH(x));for(R_xlen_t i=0;i<XLENGTH(x);++i) z[i]=number(x,i);return z;
}
Mat mat(SEXP x) {
    SEXP d=Rf_getAttrib(x,R_DimSymbol);
    require(TYPEOF(d)==INTSXP&&XLENGTH(d)==2,"Expected a matrix.");
    Mat z(INTEGER(d)[0],INTEGER(d)[1]);
    for(R_xlen_t i=0;i<XLENGTH(x);++i) z.x[i]=number(x,i);
    return z;
}
std::string str(SEXP x) {require(TYPEOF(x)==STRSXP&&XLENGTH(x)==1,"Expected one string.");return CHAR(STRING_ELT(x,0));}
Obs observation(SEXP x) {
    Obs z;z.Y=mat(get(x,"Y"));z.d=mat(get(x,"d"));z.Z=mat(get(x,"Z"));z.u=vec(get(x,"u"));z.tau=Rf_asReal(get(x,"tau"));
    require(z.Y.nr==z.d.nr&&z.Y.nc==z.d.nc&&z.u.size()==z.Y.nr&&z.Z.nr==z.Y.nr,"Observation dimensions differ.");return z;
}
Model model(SEXP par,SEXP fit,const Obs& o) {
    return Model(margin_from_string(str(get(fit,"margin"))),family_from_string(str(get(fit,"family"))),vec(par),vec(get(fit,"cuts")),Rf_asReal(get(fit,"time_scale")),o.Q(),o.Z.nc);
}
Censor censor(SEXP x) {
    Censor z;z.grid=vec(get(x,"grid"));z.H=vec(get(x,"H"));z.risk=vec(get(x,"risk"));z.Z=mat(get(x,"Z"));z.p=XLENGTH(get(x,"beta"));return z;
}
SEXP to_r(const Vec& x) {
    SEXP out=PROTECT(Rf_allocVector(REALSXP,x.size()));std::copy(x.begin(),x.end(),REAL(out));UNPROTECT(1);return out;
}
SEXP to_r(const Mat& x) {
    require(x.nr<=INT_MAX&&x.nc<=INT_MAX,"Matrix dimensions exceed R limits.");
    SEXP out=PROTECT(Rf_allocMatrix(REALSXP,static_cast<int>(x.nr),static_cast<int>(x.nc)));
    std::copy(x.x.begin(),x.x.end(),REAL(out));UNPROTECT(1);return out;
}
SEXP named_list(std::initializer_list<const char*> labels) {
    SEXP out=PROTECT(Rf_allocVector(VECSXP,labels.size())),nm=PROTECT(Rf_allocVector(STRSXP,labels.size()));
    R_xlen_t i=0;for(auto name:labels) SET_STRING_ELT(nm,i++,Rf_mkChar(name));
    Rf_setAttrib(out,R_NamesSymbol,nm);UNPROTECT(2);return out;
}
SEXP to_r(const PairGrad& x) {
    SEXP out=PROTECT(named_list({"H","beta"}));SET_VECTOR_ELT(out,0,to_r(x.H));SET_VECTOR_ELT(out,1,to_r(x.beta));UNPROTECT(1);return out;
}
template<class T> SEXP two(const std::array<T,2>& x) {
    SEXP out=PROTECT(Rf_allocVector(VECSXP,2));for(int a=0;a<2;++a) SET_VECTOR_ELT(out,a,to_r(x[a]));UNPROTECT(1);return out;
}
} // namespace

extern "C" SEXP ctw_margin(SEXP par,SEXP times,SEXP design,SEXP family,SEXP cuts,SEXP scale) {
    try {
        auto b=vec(par),t=vec(times);auto Z=mat(design);const auto mt=margin_from_string(str(family));
        require(b.size()>=Z.nc&&!t.empty(),"Invalid margin inputs.");
        std::size_t k=b.size()-Z.nc;
        Baseline base(mt,Vec(b.begin(),b.begin()+k),vec(cuts),Rf_asReal(scale));
        Vec h(Z.nr),lf(Z.nr);
        for(std::size_t i=0;i<Z.nr;++i) {
            double eta=0;for(std::size_t j=0;j<Z.nc;++j) eta+=Z(i,j)*b[k+j];
            auto v=base.eval(t[i%t.size()],eta);h[i]=v[0];lf[i]=v[1];
        }
        SEXP out=PROTECT(named_list({"h","lf"}));SET_VECTOR_ELT(out,0,to_r(h));SET_VECTOR_ELT(out,1,to_r(lf));UNPROTECT(1);return out;
    } catch(const std::exception& e) {Rf_error("%s",e.what());} return R_NilValue;
}
extern "C" SEXP ctw_log_copula(SEXP H,SEXP D,SEXP family,SEXP theta) {
    try {
        auto h=mat(H),d=mat(D);require(h.nr==d.nr&&h.nc==d.nc,"Copula argument dimensions differ.");
        auto f=h.nc==1?Family::independence:family_from_string(str(family));Copula c(f,f==Family::independence?1:Rf_asReal(theta),h.nc);
        Vec out(h.nr),v(h.nc);std::vector<unsigned char> b(h.nc);
        for(std::size_t i=0;i<h.nr;++i) {
            for(std::size_t q=0;q<h.nc;++q) {v[q]=h(i,q);b[q]=d(i,q)!=0;}
            out[i]=c.log_partial(v.data(),b.data(),h.nc);
        }
        return to_r(out);
    } catch(const std::exception& e) {Rf_error("%s",e.what());} return R_NilValue;
}
extern "C" SEXP ctw_event_loglik(SEXP par,SEXP obs,SEXP fit) {
    try {auto o=observation(obs);return to_r(loglik(model(par,fit,o),o));}
    catch(const std::exception& e) {Rf_error("%s",e.what());} return R_NilValue;
}
extern "C" SEXP ctw_event_score(SEXP par,SEXP obs,SEXP fit,SEXP step) {
    try {auto o=observation(obs);return to_r(event_score(model(par,fit,o),o,Rf_asReal(step)));}
    catch(const std::exception& e) {Rf_error("%s",e.what());} return R_NilValue;
}
extern "C" SEXP ctw_censor_fit(SEXP X,SEXP D,SEXP grid,SEXP risk,SEXP Z,SEXP km,SEXP inference) {
    try {
        auto f=censor_fit(vec(X),vec(D),vec(grid),vec(risk),mat(Z),Rf_asLogical(km)==TRUE,Rf_asLogical(inference)==TRUE);
        SEXP out=PROTECT(named_list({"H","jumpIF","meanZ","U","information","jump"}));
        SET_VECTOR_ELT(out,0,to_r(f.H));SET_VECTOR_ELT(out,1,to_r(f.jumpIF));SET_VECTOR_ELT(out,2,to_r(f.meanZ));
        SET_VECTOR_ELT(out,3,to_r(f.U));SET_VECTOR_ELT(out,4,to_r(f.info));SET_VECTOR_ELT(out,5,to_r(f.jump));UNPROTECT(1);return out;
    } catch(const std::exception& e) {Rf_error("%s",e.what());} return R_NilValue;
}
extern "C" SEXP ctw_pairs(SEXP obs,SEXP cf,SEXP ef,SEXP method,SEXP eps,SEXP inference,SEXP step) {
    try {
        std::array<Obs,2> o;std::array<Censor,2> c;std::array<Model,2> m;
        const bool use_ctw=str(method)=="ctw";
        for(int a=0;a<2;++a) {
            o[a]=observation(VECTOR_ELT(obs,a));c[a]=censor(VECTOR_ELT(cf,a));
            if(use_ctw&&o[a].Q()>1) {SEXP f=VECTOR_ELT(ef,a);m[a]=model(get(f,"par"),f,o[a]);}
        }
        auto p=pairs(o,c,m,use_ctw,Rf_asReal(eps),Rf_asLogical(inference)==TRUE,Rf_asReal(step));
        SEXP out=PROTECT(named_list({"pi","component","xi","censor_grad","event_grad"}));
        SET_VECTOR_ELT(out,0,to_r(p.pi));SET_VECTOR_ELT(out,1,to_r(p.component));SET_VECTOR_ELT(out,2,two(p.xi));
        SET_VECTOR_ELT(out,3,two(p.cg));SET_VECTOR_ELT(out,4,two(p.event_grad));UNPROTECT(1);return out;
    } catch(const std::exception& e) {Rf_error("%s",e.what());} return R_NilValue;
}
static const R_CallMethodDef CallEntries[] = {
    {"ctw_margin", reinterpret_cast<DL_FUNC>(&ctw_margin),6},
    {"ctw_log_copula", reinterpret_cast<DL_FUNC>(&ctw_log_copula),4},
    {"ctw_event_loglik", reinterpret_cast<DL_FUNC>(&ctw_event_loglik),3},
    {"ctw_event_score", reinterpret_cast<DL_FUNC>(&ctw_event_score),4},
    {"ctw_censor_fit", reinterpret_cast<DL_FUNC>(&ctw_censor_fit),7},
    {"ctw_pairs", reinterpret_cast<DL_FUNC>(&ctw_pairs),7},
    {NULL,NULL,0}
};
extern "C" void attribute_visible R_init_winIPCW(DllInfo* dll) {
    R_registerRoutines(dll,NULL,CallEntries,NULL,NULL);
    R_useDynamicSymbols(dll,FALSE);
    R_forceSymbols(dll,TRUE);
}
