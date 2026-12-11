#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj

#include "HoyerUtils.hpp"

/* ===== Main objective ===== */

template<class Type>
Type HoyerRP(objective_function<Type>* obj)
{
    using namespace density;

    /* ===== DATA ===== */

    DATA_VECTOR(lowerB);
    DATA_VECTOR(upperB);
    DATA_VECTOR(events0);
    DATA_VECTOR(events1);
    DATA_VECTOR(threshold);
    DATA_IVECTOR(ctype);
    DATA_IVECTOR(study);
    DATA_INTEGER(nstudy);

    DATA_VECTOR(knots0);      // (kmin, interior..., kmax), log scale
    DATA_VECTOR(knots1);
    DATA_SCALAR(mono_pen);    // e.g. 1e4; 0 switches the penalty off

    int n = lowerB.size();

    if(upperB.size()  != n) error("upperB size mismatch");
    if(events0.size() != n) error("events0 size mismatch");
    if(events1.size() != n) error("events1 size mismatch");
    if(ctype.size()   != n) error("ctype size mismatch");
    if(study.size()   != n) error("study size mismatch");

    /* ===== FIXED EFFECTS ===== */

    PARAMETER(alpha0);
    PARAMETER(log_delta0);
    PARAMETER(alpha1);
    PARAMETER(log_delta1);

    Type delta0 = exp(log_delta0);
    Type delta1 = exp(log_delta1);

    /* ===== SPLINE COEFFICIENTS ===== */

    PARAMETER_VECTOR(gamma0); // length = length(knots0) - 2
    PARAMETER_VECTOR(gamma1); // length = length(knots1) - 2

    if(gamma0.size() != knots0.size() - 2) error("gamma0 / knots0 size mismatch");
    if(gamma1.size() != knots1.size() - 2) error("gamma1 / knots1 size mismatch");

    /* ===== RANDOM EFFECTS ===== */

    PARAMETER(log_su0);
    PARAMETER(log_su1);
    PARAMETER(rho_trans);

    Type su0 = exp(log_su0);
    Type su1 = exp(log_su1);
    Type rho = Type(0.9999) * tanh(rho_trans);
    Type covu0u1 = rho * su0 * su1;

    PARAMETER_VECTOR(u0);
    PARAMETER_VECTOR(u1);
    if(u0.size() != nstudy || u1.size() != nstudy) error("Random effect length mismatch");

    matrix<Type> Sigma(2,2);
    Sigma(0,0) = su0 * su0;
    Sigma(1,1) = su1 * su1;
    Sigma(0,1) = covu0u1;
    Sigma(1,0) = covu0u1;

    MVNORM_t<Type> neg_log_density(Sigma);

    /* ===== NEGATIVE LOG-LIKELIHOOD ===== */

    Type nll = 0;

    vector<Type> uj(2);
    for(int j=0; j<nstudy; j++) {
        uj(0) = u0(j);
        uj(1) = u1(j);
        nll += neg_log_density(uj);
    }

    /* ===== OBSERVATION CONTRIBUTION ===== */

    for(int i=0; i<n; i++) {

        int s = study(i);
        if(s < 0 || s >= nstudy) error("study index out of bounds");

        Type logp0;
        Type logp1;

        if(ctype(i) == 1) {               /* LEFT CENSORED */
            Type logS0u = rp_logS(upperB(i), u0(s), alpha0, delta0, gamma0, knots0);
            Type logS1u = rp_logS(upperB(i), u1(s), alpha1, delta1, gamma1, knots1);
            logp0 = safe_logspace_sub(Type(0.0), logS0u);
            logp1 = safe_logspace_sub(Type(0.0), logS1u);

        } else if(ctype(i) == 2) {        /* INTERVAL CENSORED */
            Type logS0l = rp_logS(lowerB(i), u0(s), alpha0, delta0, gamma0, knots0);
            Type logS0u = rp_logS(upperB(i), u0(s), alpha0, delta0, gamma0, knots0);
            Type logS1l = rp_logS(lowerB(i), u1(s), alpha1, delta1, gamma1, knots1);
            Type logS1u = rp_logS(upperB(i), u1(s), alpha1, delta1, gamma1, knots1);
            logp0 = safe_logspace_sub(logS0l, logS0u);
            logp1 = safe_logspace_sub(logS1l, logS1u);

        } else if(ctype(i) == 3) {        /* RIGHT CENSORED */
            logp0 = rp_logS(lowerB(i), u0(s), alpha0, delta0, gamma0, knots0);
            logp1 = rp_logS(lowerB(i), u1(s), alpha1, delta1, gamma1, knots1);

        } else {
            error("ctype must be 1, 2 or 3");
        }

        nll -= events0(i) * logp0;
        nll -= events1(i) * logp1;
    }

    /* ===== MONOTONICITY PENALTY ===== */

    Type pen0 = mono_penalty(delta0, gamma0, knots0, 50);
    Type pen1 = mono_penalty(delta1, gamma1, knots1, 50);
    nll += mono_pen * (pen0 + pen1);

    /* ===== SUMMARY ROC (typical study, u = 0) ===== */

    const int nt = threshold.size();
    vector<Type> logitSurv1(nt);
    vector<Type> logitSurv0(nt);

    for(int k=0; k<nt; k++) {
        Type t = log(safe_time(threshold(k)));
        logitSurv1(k) = -rp_logitF(t, Type(0), alpha1, delta1, gamma1, knots1);
        logitSurv0(k) = -rp_logitF(t, Type(0), alpha0, delta0, gamma0, knots0);
    }

    /* ===== FINAL SAFETY GUARD ===== */

    if(!CppAD::isfinite(nll)) return Type(1e20);
    
    /* ===== HOYER PARAMETERIZATION ===== */
    Type lambda0 = Type(1) / delta0;
    Type lambda1 = Type(1) / delta1;

    Type beta0 = -alpha0 / delta0;
    Type beta1 = -alpha1 / delta1;

    /* ===== REPORT ===== */

    REPORT(alpha0);
    REPORT(delta0);
    REPORT(gamma0);
    REPORT(beta0);
    REPORT(lambda0);
    REPORT(alpha1);
    REPORT(delta1);
    REPORT(gamma1);
    REPORT(beta1);
    REPORT(lambda1);
    REPORT(su0);    
    REPORT(su1);     
    REPORT(rho);   
    REPORT(covu0u1);
    REPORT(pen0);   
    REPORT(pen1);
    REPORT(logitSurv1); //=logitSens for testdirection="greater" but logitfnr  for "less"
    REPORT(logitSurv0); //=logitfpr  for testdirection="greater" but logitspec for "less"

    ADREPORT(alpha0);
    ADREPORT(delta0);
    ADREPORT(gamma0);
    ADREPORT(beta0);
    ADREPORT(lambda0);
    ADREPORT(alpha1);
    ADREPORT(delta1);
    ADREPORT(gamma1);
    ADREPORT(beta1);
    ADREPORT(lambda1);
    ADREPORT(su0);   
    ADREPORT(su1);     
    ADREPORT(rho);  
    ADREPORT(covu0u1);
    ADREPORT(pen0);   
    ADREPORT(pen1);
    ADREPORT(logitSurv1);
    ADREPORT(logitSurv0);

    return nll;
}

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this