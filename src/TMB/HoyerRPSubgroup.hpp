#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj

#include "HoyerUtils.hpp"

/* ===== Main objective ===== */

template<class Type>
Type HoyerRPSubgroup(objective_function<Type>* obj)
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
    if(subgroup.size()!= n) error("subgroup size mismatch");
    if(study_subgroup.size() != nstudy) error("study_subgroup size mismatch");
    if(threshold_subgroup.size() != threshold.size()) error("threshold_subgroup size mismatch");

    /* ===== FIXED EFFECTS ===== */

    PARAMETER_VECTOR(alpha0);
    PARAMETER_VECTOR(log_delta0);
    PARAMETER_VECTOR(alpha1);
    PARAMETER_VECTOR(log_delta1);

    vector<Type> delta0 = exp(log_delta0);
    vector<Type> delta1 = exp(log_delta1);

    if(alpha0.size()  != nsubgroup)  error("Subgroup-specific parameter length mismatch");
    if(log_delta0.size()  != nsubgroup)  error("Subgroup-specific parameter length mismatch");
    if(alpha1.size() != nsubgroup) error("Subgroup-specific parameter length mismatch");
    if(log_delta1.size() != nsubgroup) error("Subgroup-specific parameter length mismatch");

    /* ===== SPLINE COEFFICIENTS ===== */

    PARAMETER_VECTOR(gamma0); 
    PARAMETER_VECTOR(gamma1); 

    if (knots0_offset.size() != nsubgroup + 1 || 
        knots1_offset.size() != nsubgroup + 1 ||
        gamma0_offset.size() != nsubgroup + 1 ||
        gamma1_offset.size() != nsubgroup + 1)
           error("Subgroup offset length mismatch");

    if (knots0_offset(0) != 0 ||
        knots1_offset(0) != 0 ||
        gamma0_offset(0) != 0 ||
        gamma1_offset(0) != 0)
           error("Offsets must start at zero");

    if (knots0_offset(nsubgroup) != knots0.size() ||
        knots1_offset(nsubgroup) != knots1.size() ||
        gamma0_offset(nsubgroup) != gamma0.size() ||
        gamma1_offset(nsubgroup) != gamma1.size())
           error("Offset endpoints do not match vector lengths");

    for (int g = 0; g < nsubgroup; g++) {
        int nk0 = knots0_offset(g + 1) - knots0_offset(g);
        int nk1 = knots1_offset(g + 1) - knots1_offset(g);
        int ng0 = gamma0_offset(g + 1) - gamma0_offset(g);
        int ng1 = gamma1_offset(g + 1) - gamma1_offset(g);
        if (nk0 < 2 || nk1 < 2) error("Each subgroup requires at least two knots");
        if (ng0 != nk0 - 2 || ng1 != nk1 - 2) error("Spline coefficient and knot lengths disagree");
        for (int m = knots0_offset(g) + 1; m < knots0_offset(g + 1); m++)
             if (!(knots0(m) > knots0(m - 1))) error("knots0 must increase within each subgroup");
        for (int m = knots1_offset(g) + 1; m < knots1_offset(g + 1); m++)
             if (!(knots1(m) > knots1(m - 1))) error("knots1 must increase within each subgroup");
        if (knots0_offset(g + 1) < knots0_offset(g) ||
            knots1_offset(g + 1) < knots1_offset(g) ||
            gamma0_offset(g + 1) < gamma0_offset(g) ||
            gamma1_offset(g + 1) < gamma1_offset(g)) {
            error("Subgroup offsets must be nondecreasing");
        }
    }

    /* ===== RANDOM EFFECTS ===== */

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
        if(study_subgroup(s) != g) error("Inconsistent subgroup assignment within study");
 
        vector<Type> k0 = subgroup_vector(knots0,knots0_offset,g);
        vector<Type> k1 = subgroup_vector(knots1,knots1_offset,g);
        vector<Type> gam0 = subgroup_vector(gamma0,gamma0_offset,g);
        vector<Type> gam1 = subgroup_vector(gamma1,gamma1_offset,g);

        Type logp0;
        Type logp1;

        if(ctype(i) == 1) {               /* LEFT CENSORED */
            Type logS0u = rp_logS(upperB(i), u0(s), alpha0(g), delta0(g), gam0, k0);
            Type logS1u = rp_logS(upperB(i), u1(s), alpha1(g), delta1(g), gam1, k1);
            logp0 = safe_logspace_sub(Type(0.0), logS0u);
            logp1 = safe_logspace_sub(Type(0.0), logS1u);

        } else if(ctype(i) == 2) {        /* INTERVAL CENSORED */
            Type logS0l = rp_logS(lowerB(i), u0(s), alpha0(g), delta0(g), gam0, k0);
            Type logS0u = rp_logS(upperB(i), u0(s), alpha0(g), delta0(g), gam0, k0);
            Type logS1l = rp_logS(lowerB(i), u1(s), alpha1(g), delta1(g), gam1, k1);
            Type logS1u = rp_logS(upperB(i), u1(s), alpha1(g), delta1(g), gam1, k1);
            logp0 = safe_logspace_sub(logS0l, logS0u);
            logp1 = safe_logspace_sub(logS1l, logS1u);

        } else if(ctype(i) == 3) {        /* RIGHT CENSORED */
            logp0 = rp_logS(lowerB(i), u0(s), alpha0(g), delta0(g), gam0, k0);
            logp1 = rp_logS(lowerB(i), u1(s), alpha1(g), delta1(g), gam1, k1);

        } else {
            error("ctype must be 1, 2 or 3");
        }

        nll -= events0(i) * logp0;
        nll -= events1(i) * logp1;
    }

    /* ===== MONOTONICITY PENALTY ===== */

    vector<Type> pen0(nsubgroup);
    vector<Type> pen1(nsubgroup);

    for (int g = 0; g < nsubgroup; g++) {
       vector<Type> k0 = subgroup_vector(knots0, knots0_offset, g);
       vector<Type> k1 = subgroup_vector(knots1, knots1_offset, g);
       vector<Type> gam0 = subgroup_vector(gamma0, gamma0_offset, g);
       vector<Type> gam1 = subgroup_vector(gamma1, gamma1_offset, g);
       pen0(g) = mono_penalty(delta0(g), gam0, k0, 50);
       pen1(g) = mono_penalty(delta1(g), gam1, k1, 50);
    }

    nll += mono_pen * (pen0.sum() + pen1.sum());

    /* ===== SUMMARY ROC (typical study, u = 0) ===== */

    const int nt = threshold.size();
    vector<Type> logitSurv1(nt);
    vector<Type> logitSurv0(nt);

    for (int k = 0; k < nt; k++) {
       int g = threshold_subgroup(k);
       if (g < 0 || g >= nsubgroup) error("threshold_subgroup index out of bounds");
       vector<Type> k0 = subgroup_vector(knots0, knots0_offset, g);
       vector<Type> k1 = subgroup_vector(knots1, knots1_offset, g);
       vector<Type> gam0 = subgroup_vector(gamma0, gamma0_offset, g);
       vector<Type> gam1 = subgroup_vector(gamma1, gamma1_offset, g);
       Type z = log(safe_time(threshold(k)));
       logitSurv1(k) = -rp_logitF(z, Type(0), alpha1(g), delta1(g), gam1, k1);
       logitSurv0(k) = -rp_logitF(z, Type(0), alpha0(g), delta0(g), gam0, k0);
     }

     /* ===== FINAL SAFETY GUARD ===== */

     if(!CppAD::isfinite(nll)) return Type(1e20);
    
     /* ===== HOYER PARAMETERIZATION ===== */
     
     vector<Type> lambda0(nsubgroup);
     vector<Type> lambda1(nsubgroup);
     vector<Type> beta0(nsubgroup);
     vector<Type> beta1(nsubgroup);

     for(int g = 0; g < nsubgroup; g++) {
        lambda0(g) = Type(1) / delta0(g);
        lambda1(g) = Type(1) / delta1(g);
        beta0(g) = -alpha0(g) / delta0(g);
        beta1(g) = -alpha1(g) / delta1(g);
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