#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj

#include "HoyerUtils.hpp"

/* ===== Main objective ===== */

template<class Type>
Type HoyerSubgroup(objective_function<Type>* obj)
{
    using namespace density;

    /* ===== DATA ===== */

    DATA_VECTOR(lowerB);
    DATA_VECTOR(upperB);
    DATA_VECTOR(events0);
    DATA_VECTOR(events1);
    DATA_VECTOR(threshold);
    DATA_IVECTOR(threshold_subgroup);
    DATA_IVECTOR(ctype);
    DATA_IVECTOR(study);
    DATA_IVECTOR(subgroup);
    DATA_IVECTOR(study_subgroup);
    DATA_INTEGER(nstudy);
    DATA_INTEGER(nsubgroup);
    DATA_INTEGER(dist);

    int n = lowerB.size();

    if(upperB.size()  != n) error("upperB size mismatch");
    if(events0.size() != n) error("events0 size mismatch");
    if(events1.size() != n) error("events1 size mismatch");
    if(ctype.size()   != n) error("ctype size mismatch");
    if(study.size()   != n) error("study size mismatch");
    if(subgroup.size()!= n) error("subgroup size mismatch");
    if(study_subgroup.size() != nstudy) error("study_subgroup size mismatch");
    if(threshold_subgroup.size() != threshold.size()) error("threshold_subgroup size mismatch");

    /* ===== FIXED EFFECTS ===== */

    PARAMETER_VECTOR(beta0);
    PARAMETER_VECTOR(log_lambda1);
    PARAMETER_VECTOR(log_ratio);
    PARAMETER_VECTOR(delta);

    vector<Type> beta1(nsubgroup);
    vector<Type> lambda0(nsubgroup);
    vector<Type> lambda1(nsubgroup);

    for (int g=0; g<nsubgroup; g++) {
       lambda1(g) = exp(log_lambda1(g));
       lambda0(g) = exp(log_lambda1(g) + log_ratio(g));
       beta1(g) = beta0(g) + lambda1(g) * delta(g);
    }

    if(beta0.size()  != nsubgroup)  error("Subgroup-specific parameter length mismatch");
    if(delta.size()  != nsubgroup)  error("Subgroup-specific parameter length mismatch");
    if(log_ratio.size() != nsubgroup) error("Subgroup-specific parameter length mismatch");
    if(lambda1.size() != nsubgroup) error("Subgroup-specific parameter length mismatch");

    /* ===== STUDY-LEVEL RANDOM EFFECTS ===== */

    PARAMETER_VECTOR(log_su0);
    PARAMETER_VECTOR(log_su1);
    PARAMETER_VECTOR(rho_trans);

    PARAMETER_VECTOR(u0);
    PARAMETER_VECTOR(u1);

    if(log_su0.size() != nsubgroup || log_su1.size() != nsubgroup || rho_trans.size() != nsubgroup)
       error("Subgroup covariance parameter length mismatch");
    if(u0.size() != nstudy || u1.size() != nstudy)
       error("Study-level random effect length mismatch");
    if(study_subgroup.size() != nstudy)
       error("study_subgroup size mismatch");
    
    vector<Type> su0 = exp(log_su0);
    vector<Type> su1 = exp(log_su1);
    vector<Type> rho(nsubgroup);
    vector<Type> covu0u1(nsubgroup);
  
    vector<matrix<Type>> Sigma(nsubgroup);
    for(int g=0; g<nsubgroup; g++) {
       rho(g) = Type(0.9999) * tanh(rho_trans(g));
       covu0u1(g) = rho(g) * su0(g) * su1(g);
       Sigma(g).resize(2,2);
       Sigma(g)(0,0) = su0(g) * su0(g);
       Sigma(g)(1,1) = su1(g) * su1(g);
       Sigma(g)(0,1) = covu0u1(g);
       Sigma(g)(1,0) = covu0u1(g);
    }

    /* ===== NEGATIVE LOG-LIKELIHOOD ===== */

    Type nll = 0;

    /* ===== RANDOM EFFECT CONTRIBUTION ===== */

    vector<Type> us(2);
    for(int s = 0; s < nstudy; s++) {
       int g = study_subgroup(s);
       if(g < 0 || g >= nsubgroup) error("study_subgroup index out of bounds");
       MVNORM_t<Type> neg_log_density(Sigma(g));
       us(0) = u0(s);
       us(1) = u1(s);
       nll += neg_log_density(us);
    }

    /* ===== OBSERVATION CONTRIBUTION ===== */

    for(int i=0; i<n; i++) {

        int s = study(i);
        int g = subgroup(i);

        if(s < 0 || s >= nstudy) error("study index out of bounds");
        if(g < 0 || g >= nsubgroup) error("subgroup index out of bounds");
        if(study_subgroup(s) != g)  error("Inconsistent subgroup assignment within study");
        
        Type eta0 = beta0(g) + u0(s);
        Type eta1 = beta1(g) + u1(s);

        Type lambda_0 = lambda0(g);
        Type lambda_1 = lambda1(g);

        Type logp0;
        Type logp1;

        /* ===== LEFT CENSORED ===== */

        if(ctype(i) == 1) {
            Type logS0u = log_survival(upperB(i), eta0, lambda_0, dist);
            Type logS1u = log_survival(upperB(i), eta1, lambda_1, dist);
            logp0 = safe_logspace_sub(Type(0.0), logS0u);
            logp1 = safe_logspace_sub(Type(0.0), logS1u);

        /* ===== INTERVAL CENSORED ===== */

        } else if(ctype(i) == 2) {
            Type logS0l = log_survival(lowerB(i), eta0, lambda_0, dist);
            Type logS0u = log_survival(upperB(i), eta0, lambda_0, dist);
            Type logS1l = log_survival(lowerB(i), eta1, lambda_1, dist);
            Type logS1u = log_survival(upperB(i), eta1, lambda_1, dist);
            logp0 = safe_logspace_sub(logS0l, logS0u);
            logp1 = safe_logspace_sub(logS1l, logS1u);

        /* ===== RIGHT CENSORED ===== */

        } else if(ctype(i) == 3) {
            logp0 = log_survival(lowerB(i), eta0, lambda_0, dist);
            logp1 = log_survival(lowerB(i), eta1, lambda_1, dist);

        } else {
            error("ctype must be 1, 2 or 3");
        }

        nll -= events0(i) * logp0;
        nll -= events1(i) * logp1;
    }

    /* ===== TEST-SPECIFIC SUMMARY ROC ===== */

    const int nt = threshold.size();
    if(threshold_subgroup.size() != nt) error("threshold_subgroup size mismatch");
    
    vector<Type> logitSurv1(nt);
    vector<Type> logitSurv0(nt);
   
    for(int j = 0; j < nt; j++) {
        int g = threshold_subgroup(j);
        if(g < 0 || g >= nsubgroup) error("threshold_subgroup index out of bounds");
        
        logitSurv1(j) = logit_survival(threshold(j),beta1(g),lambda1(g),dist);
        logitSurv0(j) = logit_survival(threshold(j),beta0(g),lambda0(g),dist);
    }

    /* ===== FINAL SAFETY GUARD ===== */

    if(!CppAD::isfinite(nll)) return Type(1e20);

    /* ===== REPORT ===== */

    REPORT(beta0);
    REPORT(lambda0);
    REPORT(beta1);
    REPORT(lambda1);
    REPORT(su0);
    REPORT(su1);
    REPORT(rho);
    REPORT(covu0u1);
    REPORT(log_ratio);
    REPORT(delta);

    REPORT(logitSurv1); //=logitSens for testdirection="greater" but logitfnr  for testdirection="less"
    REPORT(logitSurv0); //=logitfpr  for testdirection="greater" but logitspec for testdirection="less"

    ADREPORT(beta0);
    ADREPORT(lambda0);
    ADREPORT(beta1);
    ADREPORT(lambda1);
    ADREPORT(su0);
    ADREPORT(su1);
    ADREPORT(rho);
    ADREPORT(covu0u1);
    ADREPORT(log_ratio);
    ADREPORT(delta);

    ADREPORT(logitSurv1); //=logitSens for testdirection="greater" but logitfnr  for testdirection="less"
    ADREPORT(logitSurv0); //=logitfpr  for testdirection="greater" but logitspec for testdirection="less"

    return nll;
}

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this