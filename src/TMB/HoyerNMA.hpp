#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj

#include "HoyerUtils.hpp"

/* ===== Main objective ===== */

template<class Type>
Type HoyerNMA(objective_function<Type>* obj)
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
    DATA_IVECTOR(arm);
    DATA_IVECTOR(arm_test);
    DATA_INTEGER(nstudy);
    DATA_INTEGER(ntest);
    DATA_INTEGER(narm);
    DATA_INTEGER(dist);

    int n = lowerB.size();

    if(upperB.size()  != n) error("upperB size mismatch");
    if(events0.size() != n) error("events0 size mismatch");
    if(events1.size() != n) error("events1 size mismatch");
    if(ctype.size()   != n) error("ctype size mismatch");
    if(study.size()   != n) error("study size mismatch");
    if(test.size()    != n) error("test size mismatch");
    if(arm.size()     != n) error("arm size mismatch");
    if(threshold_test.size() != threshold.size()) error("threshold_test size mismatch");
    if(arm_test.size() != narm) error("arm_test size mismatch");

    /* ===== FIXED EFFECTS ===== */

    PARAMETER_VECTOR(beta0);
    PARAMETER_VECTOR(log_lambda1);
    PARAMETER_VECTOR(log_ratio);
    PARAMETER_VECTOR(delta);

    vector<Type> beta1(ntest);
    vector<Type> lambda0(ntest);
    vector<Type> lambda1(ntest);

    for (int k=0; k<ntest; k++) {
       lambda1(k) = exp(log_lambda1(k));
       lambda0(k) = exp(log_lambda1(k) + log_ratio(k));
       beta1(k) = beta0(k) + lambda1(k) * delta(k);
    }

    if(beta0.size()  != ntest)  error("Test-specific parameter length mismatch");
    if(delta.size()  != ntest)  error("Test-specific parameter length mismatch");
    if(log_ratio.size() != ntest) error("Test-specific parameter length mismatch");
    if(lambda1.size() != ntest) error("Test-specific parameter length mismatch");

    /* ===== STUDY-LEVEL RANDOM EFFECTS ===== */

    PARAMETER(log_su0);
    PARAMETER(log_su1);
    PARAMETER(rho_trans);

    Type su0 = exp(log_su0);
    Type su1 = exp(log_su1);

    // slight shrink to avoid exact singularity
    Type rho = Type(0.9999) * tanh(rho_trans);

    Type covu0u1 = rho * su0 * su1;

    PARAMETER_VECTOR(u0);
    PARAMETER_VECTOR(u1);

    if(u0.size() != nstudy || u1.size() != nstudy)
        error("Studye-level random effect length mismatch");

    matrix<Type> Sigma(2,2);
    Sigma(0,0) = su0 * su0;
    Sigma(1,1) = su1 * su1;
    Sigma(0,1) = covu0u1;
    Sigma(1,0) = covu0u1;

    MVNORM_t<Type> neg_log_density(Sigma);

    /* ===== ARM-LEVEL RANDOM EFFECTS ===== */

    PARAMETER_VECTOR(log_tau0);
    PARAMETER_VECTOR(log_tau1);
    PARAMETER_VECTOR(delta0);
    PARAMETER_VECTOR(delta1);

    vector<Type> tau0 = exp(log_tau0);
    vector<Type> tau1 = exp(log_tau1);

    if(delta0.size() != narm || delta1.size() != narm)
        error("Arm-level random effect length mismatch");

    /* ===== NEGATIVE LOG-LIKELIHOOD ===== */

    Type nll = 0;

    /* ===== RANDOM EFFECT CONTRIBUTION ===== */

    vector<Type> uj(2);

    for(int j=0; j<nstudy; j++) {
        uj(0) = u0(j);
        uj(1) = u1(j);
        nll += neg_log_density(uj);
    }

    for(int a = 0; a < narm; a++) {
        int k = arm_test(a);
        nll -= dnorm(delta0(a), Type(0), tau0(k), true);
        nll -= dnorm(delta1(a), Type(0), tau1(k), true);
    }

    /* ===== OBSERVATION CONTRIBUTION ===== */

    for(int i=0; i<n; i++) {

        int s = study(i);
        int k = test(i);
        int a = arm(i);

        if(s < 0 || s >= nstudy) error("study index out of bounds");
        if(k < 0 || k >= ntest) error("test index out of bounds");
        if(a < 0 || a >= narm) error("arm index out of bounds");
        
        Type eta0 = beta0(k) + u0(s) + delta0(a);
        Type eta1 = beta1(k) + u1(s) + delta1(a);

        Type lambda_0 = lambda0(k);
        Type lambda_1 = lambda1(k);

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
    if(threshold_test.size() != nt) error("threshold_test size mismatch");
    
    vector<Type> logitSurv1(nt);
    vector<Type> logitSurv0(nt);
   
    for(int j = 0; j < nt; j++) {
        int k = threshold_test(j);
        if(k < 0 || k >= ntest) error("threshold_test index out of bounds");
        
        logitSurv1(j) = logit_survival(threshold(j),beta1(k),lambda1(k),dist);
        logitSurv0(j) = logit_survival(threshold(j),beta0(k),lambda0(k),dist);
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
    REPORT(tau0);
    REPORT(tau1);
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
    ADREPORT(tau0);
    ADREPORT(tau1);
    ADREPORT(log_ratio);
    ADREPORT(delta);

    ADREPORT(logitSurv1); //=logitSens for testdirection="greater" but logitfnr  for testdirection="less"
    ADREPORT(logitSurv0); //=logitfpr  for testdirection="greater" but logitspec for testdirection="less"

    return nll;
}

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this