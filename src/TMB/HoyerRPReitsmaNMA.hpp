#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj

#include "HoyerUtils.hpp"

/* ===== Main objective ===== */

template<class Type>
Type HoyerRPReitsmaNMA(objective_function<Type>* obj)
{
    using namespace density;

    /* ===== DATA ===== */

    DATA_VECTOR(lowerB);
    DATA_VECTOR(upperB);
    DATA_VECTOR(events0);
    DATA_VECTOR(events1);
    DATA_VECTOR(threshold);
    DATA_IVECTOR(threshold_test);
    DATA_IVECTOR(ctype);
    DATA_IVECTOR(study);
    DATA_IVECTOR(test);
    DATA_IVECTOR(test_type); // 0 = continuous, 1 = binary;
    DATA_IVECTOR(arm);
    DATA_IVECTOR(arm_test);
    DATA_INTEGER(nstudy);
    DATA_INTEGER(ntest);
    DATA_INTEGER(narm);

    DATA_VECTOR(knots0);      //
    DATA_VECTOR(knots1);      //
    DATA_IVECTOR(knots0_offset);
    DATA_IVECTOR(knots1_offset);
    DATA_IVECTOR(gamma0_offset);
    DATA_IVECTOR(gamma1_offset);
    DATA_SCALAR(mono_pen);    // e.g. 1e4; 0 switches the penalty off

    int n = lowerB.size();

    if(upperB.size()  != n) error("upperB size mismatch");
    if(events0.size() != n) error("events0 size mismatch");
    if(events1.size() != n) error("events1 size mismatch");
    if(ctype.size()   != n) error("ctype size mismatch");
    if(study.size()   != n) error("study size mismatch");
    if(test.size()    != n) error("test size mismatch");
    if(arm.size()     != n) error("arm size mismatch");
    if(threshold_test.size() != threshold.size()) error("threshold_test size mismatch");
    if (test_type.size() != ntest) error("test_type size mismatch");
    for (int k = 0; k < ntest; k++) {
       if (test_type(k) != 0 && test_type(k) != 1) error("test_type must contain only 0 or 1");
    }
    if(arm_test.size() != narm) error("arm_test size mismatch");

    /* ===== FIXED EFFECTS ===== */

    PARAMETER_VECTOR(alpha0);
    PARAMETER_VECTOR(log_delta0);
    PARAMETER_VECTOR(alpha1);
    PARAMETER_VECTOR(log_delta1);

    vector<Type> delta0 = exp(log_delta0);
    vector<Type> delta1 = exp(log_delta1);

    if(alpha0.size()  != ntest)  error("Test-specific parameter length mismatch");
    if(log_delta0.size()  != ntest)  error("Test-specific parameter length mismatch");
    if(alpha1.size() != ntest) error("Test-specific parameter length mismatch");
    if(log_delta1.size() != ntest) error("Test-specific parameter length mismatch");

    /* ===== SPLINE COEFFICIENTS ===== */

    PARAMETER_VECTOR(gamma0); 
    PARAMETER_VECTOR(gamma1); 

    if (knots0_offset.size() != ntest + 1 || 
        knots1_offset.size() != ntest + 1 ||
        gamma0_offset.size() != ntest + 1 ||
        gamma1_offset.size() != ntest + 1)
           error("Test offset length mismatch");

    if (knots0_offset(0) != 0 ||
        knots1_offset(0) != 0 ||
        gamma0_offset(0) != 0 ||
        gamma1_offset(0) != 0)
           error("Offsets must start at zero");

    if (knots0_offset(ntest) != knots0.size() ||
        knots1_offset(ntest) != knots1.size() ||
        gamma0_offset(ntest) != gamma0.size() ||
        gamma1_offset(ntest) != gamma1.size())
           error("Offset endpoints do not match vector lengths");

    for (int k = 0; k < ntest; k++) {
        int nk0 = knots0_offset(k + 1) - knots0_offset(k);
        int nk1 = knots1_offset(k + 1) - knots1_offset(k);
        int ng0 = gamma0_offset(k + 1) - gamma0_offset(k);
        int ng1 = gamma1_offset(k + 1) - gamma1_offset(k);
        if (nk0 < 2 || nk1 < 2) error("Each test requires at least two knots");
        if (ng0 != nk0 - 2 || ng1 != nk1 - 2) error("Spline coefficient and knot lengths disagree");
        for (int m = knots0_offset(k) + 1; m < knots0_offset(k + 1); m++)
             if (!(knots0(m) > knots0(m - 1))) error("knots0 must increase within each subgroup");
        for (int m = knots1_offset(k) + 1; m < knots1_offset(k + 1); m++)
             if (!(knots1(m) > knots1(m - 1))) error("knots1 must increase within each subgroup");
        if (knots0_offset(k + 1) < knots0_offset(k) ||
            knots1_offset(k + 1) < knots1_offset(k) ||
            gamma0_offset(k + 1) < gamma0_offset(k) ||
            gamma1_offset(k + 1) < gamma1_offset(k)) {
            error("Test offsets must be nondecreasing");
        }
    }

    /* ===== RANDOM EFFECTS (STUDY-LEVEL) ===== */

    PARAMETER(log_su0);
    PARAMETER(log_su1);
    PARAMETER(rho_trans);

    Type su0 = exp(log_su0);
    Type su1 = exp(log_su1);
    Type rho = Type(0.9999) * tanh(rho_trans);
    Type covu0u1 = rho * su0 * su1;

    PARAMETER_VECTOR(u0);
    PARAMETER_VECTOR(u1);

    if (u0.size() != nstudy || u1.size() != nstudy)
       error("Study-level random effect length mismatch");  
    
    matrix<Type> Sigma(2, 2);
    Sigma(0, 0) = su0 * su0;
    Sigma(1, 1) = su1 * su1;
    Sigma(0, 1) = covu0u1;
    Sigma(1, 0) = covu0u1;
    
    MVNORM_t<Type> neg_log_density(Sigma);

    /* ===== RANDOM EFFECTS (ARM-LEVEL) ===== */

    PARAMETER_VECTOR(log_tau0);
    PARAMETER_VECTOR(log_tau1);

    vector<Type> tau0 = exp(log_tau0);
    vector<Type> tau1 = exp(log_tau1);

    PARAMETER_VECTOR(v0);
    PARAMETER_VECTOR(v1);

    if (v0.size() != narm || v1.size() != narm) error("Arm-level random effect length mismatch");

    /* ===== NEGATIVE LOG-LIKELIHOOD ===== */

    Type nll = 0;

    /* ===== RANDOM EFFECT CONTRIBUTION ===== */

    vector<Type> us(2);
    for(int s = 0; s < nstudy; s++) {
       us(0) = u0(s);
       us(1) = u1(s);
       nll += neg_log_density(us);
    }
    
    for(int a = 0; a < narm; a++) {
       int k = arm_test(a);
       if (k < 0 || k >= ntest) error("arm_test index out of bounds");
       nll -= dnorm(v0(a), Type(0), tau0(k), true);
       nll -= dnorm(v1(a), Type(0), tau1(k), true);
    }

    /* ===== OBSERVATION CONTRIBUTION ===== */

    for(int i=0; i<n; i++) {

        int s = study(i);
        int k = test(i);
        int a = arm(i);

        if(s < 0 || s >= nstudy) error("study index out of bounds");
        if(k < 0 || k >= ntest) error("test index out of bounds");
        if(a < 0 || a >= narm) error("arm index out of bounds");
 
        vector<Type> k0 = subgroup_vector(knots0,knots0_offset,k);
        vector<Type> k1 = subgroup_vector(knots1,knots1_offset,k);
        vector<Type> gam0 = subgroup_vector(gamma0,gamma0_offset,k);
        vector<Type> gam1 = subgroup_vector(gamma1,gamma1_offset,k);

        Type eta0 = u0(s) + v0(a);
        Type eta1 = u1(s) + v1(a);

        Type logp0;
        Type logp1;

        if(test_type(k) == 1){
            Type lf0 = alpha0(k) + eta0;
            Type lf1 = alpha1(k) + eta1;

            if(ctype(i)==1){ // Negative test result: F0 and F1
                logp0 = -logspace_add(Type(0),-lf0);
                logp1 = -logspace_add(Type(0),-lf1);
            } else if(ctype(i) == 3){ // Positive test result S0 and S1
                logp0 = -logspace_add(Type(0), lf0);
                logp1 = -logspace_add(Type(0), lf1);
            } else {
                error("Binary tests most be left- or right-censored observations");
            }

        } else if(test_type(k) == 0){
            if(ctype(i) == 1) {               /* LEFT CENSORED */
            Type logS0u = rp_logS(upperB(i), eta0, alpha0(k), delta0(k), gam0, k0);
            Type logS1u = rp_logS(upperB(i), eta1, alpha1(k), delta1(k), gam1, k1);
            logp0 = safe_logspace_sub(Type(0.0), logS0u);
            logp1 = safe_logspace_sub(Type(0.0), logS1u);

            } else if(ctype(i) == 2) {        /* INTERVAL CENSORED */
            Type logS0l = rp_logS(lowerB(i), eta0, alpha0(k), delta0(k), gam0, k0);
            Type logS0u = rp_logS(upperB(i), eta0, alpha0(k), delta0(k), gam0, k0);
            Type logS1l = rp_logS(lowerB(i), eta1, alpha1(k), delta1(k), gam1, k1);
            Type logS1u = rp_logS(upperB(i), eta1, alpha1(k), delta1(k), gam1, k1);
            logp0 = safe_logspace_sub(logS0l, logS0u);
            logp1 = safe_logspace_sub(logS1l, logS1u);

            } else if(ctype(i) == 3) {        /* RIGHT CENSORED */
            logp0 = rp_logS(lowerB(i), eta0, alpha0(k), delta0(k), gam0, k0);
            logp1 = rp_logS(lowerB(i), eta1, alpha1(k), delta1(k), gam1, k1);
            } else {
            error("ctype must be 1, 2 or 3");
            }
        } else {
            error("test_type must be 0 or 1");
        }

        nll -= events0(i) * logp0;
        nll -= events1(i) * logp1;
    }

    /* ===== MONOTONICITY PENALTY ===== */

    vector<Type> pen0(ntest);
    vector<Type> pen1(ntest);

    for (int k = 0; k < ntest; k++) {
       if(test_type(k)==1){
          pen0(k) = Type(0);
          pen1(k) = Type(0);
       }
       if(test_type(k)==0){
          vector<Type> k0 = subgroup_vector(knots0, knots0_offset, k);
          vector<Type> k1 = subgroup_vector(knots1, knots1_offset, k);
          vector<Type> gam0 = subgroup_vector(gamma0, gamma0_offset, k);
          vector<Type> gam1 = subgroup_vector(gamma1, gamma1_offset, k);
          pen0(k) = mono_penalty(delta0(k), gam0, k0, 50);
          pen1(k) = mono_penalty(delta1(k), gam1, k1, 50);
       }
    }

    nll += mono_pen * (pen0.sum() + pen1.sum());

    /* ===== SUMMARY ROC (typical study, u = 0) ===== */

    const int nt = threshold.size();
    vector<Type> logitSurv1(nt);
    vector<Type> logitSurv0(nt);

    for (int j = 0; j < nt; j++) {
       int k = threshold_test(j);
       if (k < 0 || k >= ntest) error("threshold_test index out of bounds");
       if(test_type(k) == 1){
          logitSurv1(j) = -alpha1(k);
          logitSurv0(j) = -alpha0(k);
       }
       if(test_type(k) == 0){
          vector<Type> k0 = subgroup_vector(knots0, knots0_offset, k);
          vector<Type> k1 = subgroup_vector(knots1, knots1_offset, k);
          vector<Type> gam0 = subgroup_vector(gamma0, gamma0_offset, k);
          vector<Type> gam1 = subgroup_vector(gamma1, gamma1_offset, k);
          Type z = log(safe_time(threshold(j)));
          logitSurv1(j) = -rp_logitF(z, Type(0), alpha1(k), delta1(k), gam1, k1);
          logitSurv0(j) = -rp_logitF(z, Type(0), alpha0(k), delta0(k), gam0, k0);
       }
     }

     /* ===== FINAL SAFETY GUARD ===== */

     if(!CppAD::isfinite(nll)) return Type(1e20);
    
     /* ===== HOYER PARAMETERIZATION ===== */
     
     vector<Type> lambda0(ntest);
     vector<Type> lambda1(ntest);
     vector<Type> beta0(ntest);
     vector<Type> beta1(ntest);

     for(int k = 0; k < ntest; k++) {
        if(test_type(k) == 0){
           lambda0(k) = Type(1) / delta0(k);
           lambda1(k) = Type(1) / delta1(k);
           beta0(k) = -alpha0(k) / delta0(k);
           beta1(k) = -alpha1(k) / delta1(k);
        }
        if(test_type(k) == 1){
           lambda0(k) = Type(0);
           lambda1(k) = Type(0);
           beta0(k) = Type(0);
           beta1(k) = Type(0);
        }
     }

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
    REPORT(tau0);
    REPORT(tau1);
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
    ADREPORT(tau0);
    ADREPORT(tau1);
    ADREPORT(pen0);   
    ADREPORT(pen1);
    ADREPORT(logitSurv1);
    ADREPORT(logitSurv0);

    return nll;
}

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this