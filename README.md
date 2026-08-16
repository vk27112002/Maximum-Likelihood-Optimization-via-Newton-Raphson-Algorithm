# Parameter Estimation for Exponentiated Exponential Distribution

## Overview
This repository contains the implementation of Maximum Likelihood Estimation (MLE) and Bootstrap resampling methods to estimate the parameters of an Exponentiated Exponential (EE) distribution[cite: 3]. The algorithms were evaluated on a dataset consisting of 25 observed lifetime values[cite: 3].

## Model Framework
The Exponentiated Exponential (EE) distribution generalizes the classical exponential model by introducing a shape parameter $\alpha>0$ alongside the rate parameter $\lambda>0$[cite: 3].
*   **Cumulative Distribution Function (CDF):** $F(x;\alpha,\lambda)=(1-e^{-\lambda x})^\alpha$ for $x>0$[cite: 3].
*   **Probability Density Function (PDF):** $f(x;\alpha,\lambda)=\alpha\lambda e^{-\lambda x}(1-e^{-\lambda x})^{\alpha-1}$ for $x>0$[cite: 3].

## Methodology

### 1. Maximum Likelihood Estimation (MLE)
The project utilizes a profile log-likelihood approach to reduce the optimization problem to a single variable[cite: 3]. 
*   **Profile Estimator:** $\hat{\alpha}(\lambda)=-n/\sum_{i=1}^{n}\ln(1-e^{-\lambda x_i})$[cite: 3].
*   **Optimization Algorithm:** A custom Newton-Raphson algorithm is used to find the root of the concentrated score function $g(\lambda)$[cite: 3].
*   **Initialization:** Initial guesses are derived from the sample median ($m=1.355$), yielding $\lambda^{(0)}=0.5115$ and $\alpha^{(0)}=1.3434$[cite: 3].
*   **Convergence Criterion:** The algorithm terminates when the combined absolute change $\Delta=|\lambda^{(k+1)}-\lambda^{(k)}|+|\alpha^{(k+1)}-\alpha^{(k)}|<10^{-3}$ or after 120 iterations[cite: 3].

### 2. Bootstrap Validation ($B=500$ Replications)
To quantify estimation uncertainty, 95% confidence intervals were constructed using two distinct resampling techniques[cite: 3]:
*   **Parametric Bootstrap:** Generates new samples from the fitted EE distribution using the probability integral transform $X^*=-(1/\hat{\lambda})\ln(1-U^{1/\hat{\alpha}})$[cite: 3]. This method assesses estimation uncertainty under strict model assumptions[cite: 3].
*   **Non-Parametric Bootstrap:** Resamples directly from the observed data with replacement to evaluate the estimator's robustness against model misspecification[cite: 3].

## Key Results
The Newton-Raphson algorithm successfully converged in **24 iterations**[cite: 3]. The resulting shape parameter $\hat{\alpha}=5.0862$ indicates an increasing hazard rate, which is characteristic of an ageing or wear-out process[cite: 3].

### Parameter Estimates and 95% Confidence Intervals
| Parameter | MLE Estimate | Parametric CI (2.5%, 97.5%) | Non-Parametric CI (2.5%, 97.5%) | Width Ratio |
| :--- | :--- | :--- | :--- | :--- |
| **Shape ($\alpha$)** | 5.0862[cite: 3] | (2.9062, 12.6844)[cite: 3] | (3.2871, 14.8624)[cite: 3] | 1.17[cite: 3] |
| **Rate ($\lambda$)** | 1.5221[cite: 3] | (1.1270, 2.3978)[cite: 3] | (1.2182, 2.3178)[cite: 3] | 0.89[cite: 3] |

### Inferences
*   Both parametric and non-parametric bootstrap methods successfully produced intervals that contain the MLEs and are mutually consistent[cite: 3].
*   The non-parametric confidence intervals are wider for the shape parameter ($\alpha$) but narrower for the rate parameter ($\lambda$) when compared to the parametric intervals[cite: 3].
*   This discrepancy in interval width reflects the different sources of uncertainty: parametric intervals account for model-specification uncertainty, whereas non-parametric intervals capture empirical sampling variability[cite: 3].
