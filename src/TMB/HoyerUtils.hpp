#ifndef HOYER_UTILS_HPP
#define HOYER_UTILS_HPP

/* ===== Log survival function ===== */

template<class Type>
Type safe_logspace_sub(Type a, 
                       Type b) {
    Type eps = Type(1e-12);
    return CppAD::CondExpLt(a - b, eps, a + log(eps), logspace_sub(a, b));
}

template<class Type>
Type safe_time(Type t) {
    // Prevent log(0) or log(negative)
    return CppAD::CondExpGt(t, Type(1e-12), t, Type(1e-12));
}

template<class Type>
Type log_survival(Type t,
                  Type eta,
                  Type lambda,
                  int dist){

    t = safe_time(t);

    if(dist == 1) {            // Weibull
        Type log_a = (log(t) - eta) / lambda;
        Type log_a_clamped = CppAD::CondExpGt(log_a, Type(50), Type(50), log_a);
        Type a = exp(log_a_clamped);
        return -a;

    } else if(dist == 2) {     // Log-normal
        Type z = (log(t) - eta) / lambda;
        Type Phi = pnorm(z);
        Type eps = Type(1e-16);
        Phi = CppAD::CondExpLt(Phi, eps, eps, Phi);
        Type logPhi = log(Phi);
        return safe_logspace_sub(Type(0.0), logPhi);

    } else if(dist == 3) {     // Log-logistic
        Type z = (eta - log(t)) / lambda;
        return -logspace_add(Type(0.0), -z);

    } else {
        error("dist must be 1 (=weibull), 2 (=lognormal) or 3 (=loglogistic)");
        return Type(0);
    }
}

/* ===== logit( P(T > t) ) computed in log-space ===== */

template<class Type>
Type logit_survival(Type t,
                    Type eta,
                    Type lambda,
                    int dist){

    // --- Ensure valid time ---
    t = safe_time(t);

    if(dist == 1) {            // Weibull
        Type log_a = (log(t) - eta) / lambda;
        Type log_a_clamped = CppAD::CondExpGt(log_a, Type(50), Type(50), log_a);
        Type a = exp(log_a_clamped);
        Type logS = -a;
        Type log1mS = safe_logspace_sub(Type(0.0), logS);
        return logS - log1mS;

    } else if(dist == 2) {     // Log-normal
        Type z = (log(t) - eta) / lambda;
        Type Phi = pnorm(z);
        Type eps = Type(1e-16);
        Phi = CppAD::CondExpLt(Phi, eps, eps, Phi);
        Type logPhi = log(Phi);
        Type logS = safe_logspace_sub(Type(0.0), logPhi);
        return logS - logPhi;

    } else if(dist == 3) {     // Log-logistic
        return (eta - log(t)) / lambda;

    } else {
        error("dist must be 1 (=weibull), 2 (=lognormal) or 3 (=loglogistic)");
        return Type(0);
    }
}

/* ===== Royston-Parmar restricted cubic spline, log-odds scale ===== */

template<class Type>
Type pos3(Type x) { 
     return CppAD::CondExpGt(x, Type(0), x * x * x, Type(0)); 
}

template<class Type>
Type pos2(Type x) { 
     return CppAD::CondExpGt(x, Type(0), x * x, Type(0)); 
}

template<class Type>
Type rp_logitF(Type z,
               Type u,
               Type alpha,
               Type delta,
               vector<Type> gamma,
               vector<Type> knots) {
    Type out = alpha + delta * z + u;
    int K = knots.size();
    Type kmin = knots(0);
    Type kmax = knots(K - 1);
    Type kref = knots(K - 2);
    Type rng = kmax - kmin;
    for (int m = 0; m < gamma.size(); m++) {
        Type k = knots(m);
        Type r = (kmax - k) / (kmax - kref);
        Type v = pos3(z - k) - r * pos3(z - kref) + (r - Type(1)) * pos3(z - kmax);
        out += gamma(m) * v / (rng * rng);
    }
    return out;
}

template<class Type>
Type rp_dlogitF(Type z,
                Type delta,
                vector<Type> gamma,
                vector<Type> knots) {
    Type out = delta;
    int K = knots.size();
    Type kmin = knots(0);
    Type kmax = knots(K - 1);
    Type kref = knots(K - 2);
    Type rng = kmax - kmin;
    for (int m = 0; m < gamma.size(); m++) {
        Type k = knots(m);
        Type r = (kmax - k) / (kmax - kref);
        Type dv = Type(3) * ( pos2(z - k) - r * pos2(z - kref) + (r - Type(1)) * pos2(z - kmax) );
        out += gamma(m) * dv / (rng * rng);
    }
    return out;
}

template<class Type>
Type rp_logS(Type t, 
             Type u, 
             Type alpha,
             Type delta,
             vector<Type> gamma, 
             vector<Type> knots) {
    t = safe_time(t);
    Type lf = rp_logitF(log(t), u, alpha, delta, gamma, knots);
    return -logspace_add(Type(0), lf);          
}

template<class Type>
Type mono_penalty(Type delta,
                  vector<Type> gamma, 
                  vector<Type> knots, 
                  int ng) {
    Type kmin = knots(0);
    Type kmax = knots(knots.size() - 1);
    Type pen = 0;
    for (int g = 0; g < ng; g++) {
        Type z = kmin + (kmax - kmin) * Type(g) / Type(ng - 1);
        Type d = rp_dlogitF(z, delta, gamma, knots);
        Type neg = CppAD::CondExpLt(d, Type(0), -d, Type(0));
        pen += neg * neg;
    }
    return pen;
}

/* ===== EXTRACT SUBGROUP/TEST VECTOR ===== */

template<class Type>
vector<Type> subgroup_vector(vector<Type> x,
                             vector<int> offset,
                             int g){
    int start = offset(g);
    int end = offset(g + 1);
    vector<Type> out(end - start);
    for (int m = start; m < end; m++) { out(m - start) = x(m); }
    return out;
}

#endif