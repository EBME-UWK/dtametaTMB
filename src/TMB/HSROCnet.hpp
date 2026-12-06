#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR obj

template<class Type>
Type HSROCnet(objective_function<Type>* obj)
{
    using namespace density;

    /* ===== DATA ===== */
    DATA_VECTOR(TP);
    DATA_VECTOR(FP);
    DATA_VECTOR(FN);
    DATA_VECTOR(TN);
    DATA_FACTOR(study);  // 0, ..., I-1
    DATA_FACTOR(test);   // 0, ..., K-1
    DATA_VECTOR(spec);

    int N = TP.size();
    int nspec = spec.size();

    if(FP.size() != N)
        error("FP and TP must have equal lengths");

    if(FN.size() != N)
        error("FN and TP must have equal lengths");

    if(TN.size() != N)
        error("TN and TP must have equal lengths");

    if(study.size() != N)
        error("study and TP must have equal lengths");

    if(test.size() != N)
        error("test and TP must have equal lengths");

    /* =====  VALIDATE SPEC GRID ===== */
    for(int j=0; j<nspec; j++)
    {
        double sp = asDouble(spec(j));
        if(!R_finite(sp)) error("spec contains non-finite values");
        if(sp <= 0.0 || sp >= 1.0) error("All values in spec must satisfy 0 < spec < 1");
    }

    int I = 0;
    for(int r = 0; r < N; r++)
    {
        if(study(r) > I)
            I = study(r);
    }
    I++;

    int K = 0;
    for(int r = 0; r < N; r++)
    {
        if(test(r) > K)
            K = test(r);
    }
    K++;

    /* ===== FIXED EFFECTS ===== */
    // Test-specific accuracy and threshold parameters
    PARAMETER_VECTOR(Lambda);
    PARAMETER_VECTOR(Theta);
    PARAMETER_VECTOR(beta);

    if(Lambda.size() != K)
        error("Lambda length must equal number of tests");

    if(Theta.size() != K)
        error("Theta length must equal number of tests");

    if(beta.size() != K)
        error("beta length must equal number of tests");

    /* ===== STUDY-LEVEL HETEROGENEITY ===== */
    PARAMETER(log_sigma_alpha);
    PARAMETER(log_sigma_theta);

    Type sigma_alpha = exp(log_sigma_alpha);
    Type sigma_theta = exp(log_sigma_theta);

    PARAMETER_VECTOR(alpha);
    PARAMETER_VECTOR(theta);

    if(alpha.size() != I)
        error("alpha length must equal number of studies");

    if(theta.size() != I)
        error("theta length must equal number of studies");

    /* ===== ARM-LEVEL RESIDUAL HETEROGENEITY ===== */
    PARAMETER(log_tau_alpha);
    PARAMETER(log_tau_theta);

    Type tau_alpha = exp(log_tau_alpha);
    Type tau_theta = exp(log_tau_theta);

    PARAMETER_VECTOR(delta_alpha);
    PARAMETER_VECTOR(delta_theta);

    if(delta_alpha.size() != N)
        error("delta_alpha length must equal number of arms");

    if(delta_theta.size() != N)
        error("delta_theta length must equal number of arms");

    /* ===== NEGATIVE LOG-LIKELIHOOD ===== */
    Type nll = Type(0.0);

    // Independent study-level accuracy and threshold effects
    nll -= sum(dnorm(alpha,Type(0.0),sigma_alpha,true));
    nll -= sum(dnorm(theta,Type(0.0),sigma_theta,true));

    // Independent arm-level accuracy and threshold effects
    nll -= sum(dnorm(delta_alpha,Type(0.0),tau_alpha,true));
    nll -= sum(dnorm(delta_theta,Type(0.0),tau_theta,true));

    /* ===== CONDITIONAL BINOMIAL LIKELIHOOD ===== */
    for(int r = 0; r < N; r++)
    {
        int i = study(r);
        int k = test(r);

        Type Lambda_ik = Lambda(k) + alpha(i) + delta_alpha(r);
        Type Theta_ik = Theta(k) + theta(i) + delta_theta(r);

        Type exp_minus_half_beta_k = exp(-beta(k) / Type(2.0));
        Type exp_plus_half_beta_k = exp(beta(k) / Type(2.0));

        Type eta_lsens = ( Theta_ik + Lambda_ik / Type(2.0) ) * exp_minus_half_beta_k;
        Type eta_lspec =-( Theta_ik - Lambda_ik / Type(2.0) ) * exp_plus_half_beta_k;

        Type sens = invlogit(eta_lsens);
        Type spec = invlogit(eta_lspec);

        Type n_sens = TP(r) + FN(r);
        Type n_spec = TN(r) + FP(r);

        nll -= dbinom(TP(r), n_sens, sens, true);
        nll -= dbinom(TN(r), n_spec, spec, true);
    }

    /* ===== VARIANCE COMPONENTS ===== */
    Type sigma2_alpha = sigma_alpha * sigma_alpha;
    Type sigma2_theta = sigma_theta * sigma_theta;
    Type tau2_alpha = tau_alpha * tau_alpha;
    Type tau2_theta = tau_theta * tau_theta;

    // Total latent variance for a study-test arm
    Type total_var_alpha = sigma2_alpha + tau2_alpha;
    Type total_var_theta = sigma2_theta + tau2_theta;

    // Correlation between two different arms in the same study, separately for latent accuracy and threshold
    Type icc_alpha = sigma2_alpha / total_var_alpha;
    Type icc_theta = sigma2_theta / total_var_theta;

    /* ===== REFERENCE-TEST CONTRASTS ===== */
    vector<Type> xi(K - 1);
    vector<Type> gamma(K - 1);
    vector<Type> delta(K - 1);

    if(K > 1)
    {
        for(int k = 1; k < K; k++)
        {
            xi(k - 1) = Lambda(k) - Lambda(0);
            gamma(k - 1) = Theta(k) - Theta(0);
            delta(k - 1) = beta(k) - beta(0);
        }
    }

  /* =====  SROC calculations ===== */
    matrix<Type> logitsens(nspec,K);
    matrix<Type> sens(nspec,K);

    for(int k=0; k<K; k++)
    {
        for(int j=0; j<nspec; j++)
        {
            logitsens(j,k) = Lambda(k) * exp(-beta(k) / Type(2.0)) - exp(-beta(k)) * logit(spec(j));
            sens(j,k) = invlogit(logitsens(j,k));
        }
    }
    
    /* ===== REPORTS ===== */
    REPORT(Lambda);
    REPORT(Theta);
    REPORT(beta);

    REPORT(sigma2_alpha);
    REPORT(sigma2_theta);

    REPORT(tau2_alpha);
    REPORT(tau2_theta);

    REPORT(total_var_alpha);
    REPORT(total_var_theta);
    REPORT(icc_alpha);
    REPORT(icc_theta);

    REPORT(logitsens);
    REPORT(sens);

    if(K > 1)
    {
        REPORT(xi);
        REPORT(gamma);
        REPORT(delta);
    }

    /* ===== DELTA-METHOD REPORTS ===== */
    ADREPORT(Lambda);
    ADREPORT(Theta);
    ADREPORT(beta);

    ADREPORT(sigma2_alpha);
    ADREPORT(sigma2_theta);

    ADREPORT(tau2_alpha);
    ADREPORT(tau2_theta);

    ADREPORT(total_var_alpha);
    ADREPORT(total_var_theta);
    ADREPORT(icc_alpha);
    ADREPORT(icc_theta);

    ADREPORT(logitsens);
    ADREPORT(sens);

    if(K > 1)
    {
        ADREPORT(xi);
        ADREPORT(gamma);
        ADREPORT(delta);
    }

    return nll;
}

#undef TMB_OBJECTIVE_PTR
#define TMB_OBJECTIVE_PTR this