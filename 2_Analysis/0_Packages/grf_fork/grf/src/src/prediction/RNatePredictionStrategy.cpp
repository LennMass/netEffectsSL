/*-------------------------------------------------------------------------------
  Copyright (c) 2024 GRF Contributors.

  This file is part of generalized random forest (grf).

  grf is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  grf is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with grf. If not, see <http://www.gnu.org/licenses/>.
 #-------------------------------------------------------------------------------*/

#include <cmath>
#include <vector>

#include "commons/Data.h"
#include "commons/utility.h"
#include "prediction/RNatePredictionStrategy.h"

namespace grf {

const std::size_t RNatePredictionStrategy::OUTCOME = 0;
const std::size_t RNatePredictionStrategy::COST = 1;
const std::size_t RNatePredictionStrategy::TREATMENT = 2;
const std::size_t RNatePredictionStrategy::INSTRUMENT = 3;
const std::size_t RNatePredictionStrategy::OUTCOME_INSTRUMENT = 4;
const std::size_t RNatePredictionStrategy::COST_INSTRUMENT = 5;
const std::size_t RNatePredictionStrategy::TREATMENT_INSTRUMENT = 6;
const std::size_t RNatePredictionStrategy::INSTRUMENT_INSTRUMENT = 7;
const std::size_t RNatePredictionStrategy::WEIGHT = 8;
const std::size_t RNatePredictionStrategy::NUM_TYPES = 9;

size_t RNatePredictionStrategy::prediction_length() const {
    return 1;
}

/**
 * In the presence of sample weights Gi, the score condition for IV forests
 * is E[psi_{mu(x),tau(x)}(Yi, Ci, Wi, Zi, Gi) | Xi = x] = 0, where
 *
 * psi_{mu_Y,tau}^1(Yi, Wi, Zi, Gi) = Gi Zi (Yi - Wi tau_Y - mu),
 * psi_{mu_Y,tau}^2(Yi, Wi, Zi, Gi) = Gi (Yi - Wi tau - mu),
 * 
 * psi_{mu_C,tau}^1(Ci, Wi, Zi, Gi) = Gi Zi (Yi - Wi tau_C - mu),
 * psi_{mu_C,tau}^2(Ci, Wi, Zi, Gi) = Gi (Yi - Wi tau_C - mu),
 *
 * which yields an expression for tau_Y(x), tau_C(x):
 *
 * tau_Y(x) = (E[Gi Zi Yi | Xi = x] * E[Gi | Xi = x] - E[Gi Zi| Xi = x] * E[Gi Yi | Xi = x])
 *             / (E[Gi Zi Wi | Xi = x] * E[Gi | Xi = x] - E[Gi Zi| Xi = x] * E[Gi Wi | Xi = x]).
 *             
 * tau_C(x) = (E[Gi Zi Ci | Xi = x] * E[Gi | Xi = x] - E[Gi Zi| Xi = x] * E[Gi Ci | Xi = x])
 *             / (E[Gi Zi Wi | Xi = x] * E[Gi | Xi = x] - E[Gi Zi| Xi = x] * E[Gi Wi | Xi = x]).
 *
 * We estimate the effect of the treatment on outcome and cost, which yields the net effect of the treatment.
 * theta(x) = tau_Y(x) - tau_C(x).
 *
 * We then estimate all conditional expectations via forest weighting.
 */
std::vector<double> RNatePredictionStrategy::predict(const std::vector<double>& average) const {
  double instrument_effect_numerator = average.at(OUTCOME_INSTRUMENT) * average.at(WEIGHT)
    - average.at(OUTCOME) * average.at(INSTRUMENT);
	// E[G_i Y_i Z_i | X = x] * E[G_i | X = x] - E[G_i Y_i | X = x] * E[G_i Z_i | X = x]
  
  // The cost-effect estimate is computed as the ratio of the instrument effect to the first stage effect
  double cost_effect_numerator = average.at(COST_INSTRUMENT) * average.at(WEIGHT)
    - average.at(COST) * average.at(INSTRUMENT);
  // E[G_i C_i Z_i | X = x] * E[G_i | X = x] - E[G_i C_i | X = x] * E[G_i Z_i | X = x]
  double first_stage_numerator = average.at(TREATMENT_INSTRUMENT) * average.at(WEIGHT)
    - average.at(TREATMENT) * average.at(INSTRUMENT);
  // E[G_i W_i Z_i | X = x] * E[G_i | X = x] - E[G_i W_i | X = x] * E[G_i Z_i | X = x]
  

  return { instrument_effect_numerator / first_stage_numerator - cost_effect_numerator / first_stage_numerator};
}

/**
 * Continuing from above, the Hessian V(x) associated with our estimating equation is
 *
 * V11(x) = E[Gi Zi Wi | Xi = x],
 * V12(x) = E[Gi Zi | Xi = x],
 * V21(x) = E[Gi Wi | Xi = x],
 * V22(x) = E[Gi | Xi = x].
 *
 * To estimate the variance, we use the bootstrap of little bags delta
 * method, which is equivalent to using a bootstrap of little bags with
 * pseudo outcomes (all "hat" omitted in second expression for conciseness):
 *
 * rho_Yi = \xi' hat{V}^{-1} psi_{hat{mu}, hat{tau}}(Yi, Wi, Zi, Gi)
 *      = (E[Gi | Xi = x] * Gi Zi (Yi - Wi tau - mu) - E[Gi Zi | Xi = x] * Gi (Yi - Wi tau - mu))
 *           / (E[Gi Zi Wi | Xi = x] * E[Gi | Xi = x] - E[Gi Zi| Xi = x] * E[Gi Wi | Xi = x]).
 * \xi = (1 0)
 * 
 * rho_Ci = \xi' hat{V}^{-1} psi_{hat{mu}, hat{tau}}(Ci, Wi, Zi, Gi)
 *      = (E[Gi | Xi = x] * Gi Zi (Ci - Wi tau - mu) - E[Gi Zi | Xi = x] * Gi (Ci - Wi tau - mu))
 *           / (E[Gi Zi Wi | Xi = x] * E[Gi | Xi = x] - E[Gi Zi| Xi = x] * E[Gi Wi | Xi = x]).
 * \xi = (1 0)
 * 
 * As usual, we take forest-weighted estimates for the unknown quantities.
 */
std::vector<double> RNatePredictionStrategy::compute_variance(
    const std::vector<double>& average,
    const PredictionValues& leaf_values,
    size_t ci_group_size) const {

  double instrument_effect_numerator_outcome = average.at(OUTCOME_INSTRUMENT) * average.at(WEIGHT)
     - average.at(OUTCOME) * average.at(INSTRUMENT);
	// E[G_i Y_i Z_i | X = x] * E[G_i | X = x] - E[G_i Y_i | X = x] * E[G_i Z_i | X = x] 
  double first_stage_numerator = average.at(TREATMENT_INSTRUMENT) * average.at(WEIGHT)
     - average.at(TREATMENT) * average.at(INSTRUMENT);
  // E[G_i W_i Z_i | X = x] * E[G_i | X = x] - E[G_i W_i | X = x] * E[G_i Z_i | X = x] 
  double treatment_effect_estimate = instrument_effect_numerator_outcome / first_stage_numerator;
  // E[G_i Y_i Z_i | X = x] * E[G_i | X = x] - E[G_i Y_i | X = x] * E[G_i Z_i | X = x] /
  // E[G_i W_i Z_i | X = x] * E[G_i | X = x] - E[G_i W_i | X = x] * E[G_i Z_i | X = x]
  
  double instrument_effect_numerator_cost = average.at(OUTCOME_INSTRUMENT) * average.at(WEIGHT)
     - average.at(OUTCOME) * average.at(INSTRUMENT);
  // E[G_i C_i Z_i | X = x] * E[G_i | X = x] - E[G_i C_i | X = x] * E[G_i Z_i | X = x] 
  double cost_effect_estimate = instrument_effect_numerator_cost / first_stage_numerator;
  // E[G_i C_i Z_i | X = x] * E[G_i | X = x] - E[G_i C_i | X = x] * E[G_i Z_i | X = x] /
  // E[G_i W_i Z_i | X = x] * E[G_i | X = x] - E[G_i W_i | X = x] * E[G_i Z_i | X = x]

  double main_effect_estimate_out = (average.at(OUTCOME) - average.at(TREATMENT) * treatment_effect_estimate)
     / average.at(WEIGHT);
  // E[G_i Y_i | X = x] - E[G_i W_i | X = x] * treatment_effect estimate
  
  double main_effect_estimate_cost = (average.at(COST) - average.at(TREATMENT) * cost_effect_estimate)
     / average.at(WEIGHT);
  // E[G_i C_i | X = x] - E[G_i W_i | X = x] * cost_effect estimate

  double num_good_groups = 0;
  //double rho_squared_out = 0;
  //double rho_squared_cost = 0;
  //double rho_cross = 0;
  //double rho_grouped_squared_out = 0;
  //double rho_grouped_squared_cost = 0;
  //double rho_grouped_cross = 0;
  double rho_squared = 0;
  double rho_grouped_squared = 0;

  for (size_t group = 0; group < leaf_values.get_num_nodes() / ci_group_size; ++group) {
    bool good_group = true;
    for (size_t j = 0; j < ci_group_size; ++j) {
      if (leaf_values.empty(group * ci_group_size + j)) {
        good_group = false;
      }
    }
    if (!good_group) continue;

    num_good_groups++;

    //double group_rho_out = 0;
    //double group_rho_cost = 0;
    //double group_rho_cross = 0;
    double group_rho = 0;

    // Within sample variation for each bag:
    for (size_t j = 0; j < ci_group_size; ++j) {

      size_t i = group * ci_group_size + j;
      const std::vector<double>& leaf_value = leaf_values.get_values(i);

      double psi_1_out = leaf_value.at(OUTCOME_INSTRUMENT) // G_i*Y_i
                     - leaf_value.at(TREATMENT_INSTRUMENT) * treatment_effect_estimate // G_i*W_i*Z_i * treatment_effect_estimate
                     - leaf_value.at(INSTRUMENT) * main_effect_estimate_out // // G_i*Z_i * main_effect_estimate_out
                     // cost effect
                     - (+ leaf_value.at(COST_INSTRUMENT) // G_i*C_i
                     - leaf_value.at(TREATMENT_INSTRUMENT) * cost_effect_estimate  // G_i*W_i*Z_i * cost_effect_estimate
                     - leaf_value.at(INSTRUMENT) * main_effect_estimate_cost); // G_i*Z_i * main_effect_estimate_cost
      double psi_2_out = leaf_value.at(OUTCOME) // G_i*Y_i
                     - leaf_value.at(TREATMENT) * treatment_effect_estimate // G_i*W_i * treatment_effect_estimate
                     - leaf_value.at(WEIGHT) * main_effect_estimate_out // G_i * main_effect_estimate_out
                     // cost effect
                     - (+ leaf_value.at(COST) // // G_i*C_i
                     - leaf_value.at(TREATMENT) * cost_effect_estimate // G_i*W_i * cost_effect_estimate
                     - leaf_value.at(WEIGHT) * main_effect_estimate_cost); // G_i * main_effect_estimate_cost
                     

      // double psi_1_cost = leaf_value.at(COST_INSTRUMENT)
      //                - leaf_value.at(TREATMENT_INSTRUMENT) * cost_effect_estimate
      //                - leaf_value.at(INSTRUMENT) * main_effect_estimate_cost;
      // double psi_2_cost = leaf_value.at(COST)
      //                - leaf_value.at(TREATMENT) * cost_effect_estimate
      //                - leaf_value.at(WEIGHT) * main_effect_estimate_cost;

      double rho_out = (average.at(WEIGHT) * (psi_1_out) - average.at(INSTRUMENT) * (psi_2_out))/ first_stage_numerator;
      // (E[G_i | X = x] * psi_1_out - E[G_i Z_i | X = x] * psi_2_out) / E[G_i W_i Z_i | X = x] * E[G_i | X = x] - E[G_i W_i | X = x] * E[G_i Z_i | X = x]
      // double rho_cost = (average.at(WEIGHT) * (psi_1_cost) - average.at(INSTRUMENT) * (psi_2_cost))/ first_stage_numerator;
			
			// rho_i = rho_i^Y - rho_i^C
			double rho = rho_out;  //- rho_cost;
			
			rho_squared += rho * rho;
			group_rho += rho;
			
      //rho_squared_out += rho_out * rho_out;
      //rho_squared_cost += rho_cost * rho_cost;
      //rho_cross += rho_out * rho_cost;
      
      //group_rho_out += rho_squared_out;
      //group_rho_cost += rho_squared_cost;
      //group_rho_cross += rho_cross; 
    }

    //group_rho_out /= ci_group_size;
    //group_rho_cost /= ci_group_size;
    //group_rho_cross /= ci_group_size;

    //rho_grouped_squared_out += group_rho_out * group_rho_out;
    //rho_grouped_squared_cost += group_rho_cost * group_rho_cost;
    //rho_grouped_cross += group_rho_cross * group_rho_cross;
    
    group_rho /= ci_group_size;
    rho_grouped_squared += group_rho * group_rho;
    
  }
  
  double var_between = rho_grouped_squared / num_good_groups;
  double var_total = rho_squared / (num_good_groups * ci_group_size);
  
  // This is the amount by which var_between is inflated due to using small groups
  double group_noise = (var_total - var_between) / (ci_group_size - 1);
  
  // A simple variance correction, would be to use:
  // var_debiased = var_between - group_noise.
  // However, this may be biased in small samples; we do an objective
  // Bayes analysis of variance instead to avoid negative values (see end of Section 4, p. 1166. Otherwise, variance estimates might be negative).
  double var_debiased = bayes_debiaser.debias(var_between, group_noise, num_good_groups);

  //double var_between_out = rho_grouped_squared_out / num_good_groups;
  //double var_between_cost = rho_grouped_squared_cost / num_good_groups;
  //double cov_between_cross = rho_grouped_cross / num_good_groups;
  
  //double var_total_out = rho_squared_out / (num_good_groups * ci_group_size);
  //double var_total_cost = rho_squared_cost / (num_good_groups * ci_group_size);
  //double cov_total = rho_cross / (num_good_groups * ci_group_size);

  // This is the amount by which var_between is inflated due to using small groups
  //double group_noise_out = (var_total_out - var_between_out) / (ci_group_size - 1);
  //double group_noise_cost = (var_total_cost - var_between_cost) / (ci_group_size - 1);
  //double group_noise_cross = (cov_total - cov_between_cross) / (ci_group_size - 1);

  // A simple variance correction, would be to use:
  // var_debiased = var_between - group_noise.
  // However, this may be biased in small samples; we do an objective
  // Bayes analysis of variance instead to avoid negative values (see end of Section 4, p. 1166. Otherwise, variance estimates might be negative).
  //double var_debiased_out = bayes_debiaser.debias(var_between_out, group_noise_out, num_good_groups);
  //double var_debiased_cost = bayes_debiaser.debias(var_between_cost, group_noise_cost, num_good_groups);
  //double cov_debiased = bayes_debiaser.debias(cov_between_cross, group_noise_cross, num_good_groups);

  // Take sum over debiased variances
  //double var_debiased = var_debiased_out + var_debiased_cost;
  //double var_debiased = var_debiased_out + var_debiased_cost - 2 * cov_debiased;

  return { var_debiased };
}

size_t RNatePredictionStrategy::prediction_value_length() const {
  return NUM_TYPES;
}

PredictionValues RNatePredictionStrategy::precompute_prediction_values(
    const std::vector<std::vector<size_t>>& leaf_samples,
    const Data& data) const {
  size_t num_leaves = leaf_samples.size();

  std::vector<std::vector<double>> values(num_leaves);

  for (size_t i = 0; i < leaf_samples.size(); ++i) {
    size_t leaf_size = leaf_samples[i].size();
    if (leaf_size == 0) {
      continue;
    }

    double sum_Y = 0;
    double sum_W = 0;
    double sum_Z = 0;
    double sum_C = 0;
    double sum_YZ = 0;
    double sum_CZ = 0;
    double sum_WZ = 0;
    double sum_ZZ = 0;

    double sum_weight = 0.0;
    for (auto& sample : leaf_samples[i]) {
      auto weight = data.get_weight(sample);
      sum_Y += weight * data.get_outcome(sample);
      sum_W += weight * data.get_treatment(sample);
      sum_Z += weight * data.get_instrument(sample);
      sum_C += weight * data.get_cost(sample);
      sum_YZ += weight * data.get_outcome(sample) * data.get_instrument(sample);
      sum_CZ += weight * data.get_cost(sample) * data.get_instrument(sample);
      sum_WZ += weight * data.get_treatment(sample) * data.get_instrument(sample);
      sum_ZZ += weight * data.get_instrument(sample) * data.get_instrument(sample);
      sum_weight += weight;
    }

    // if total weight is very small, treat the leaf as empty
    if (std::abs(sum_weight) <= 1e-16) {
      continue;
    }
    std::vector<double>& value = values[i];
    value.resize(NUM_TYPES);

    value[OUTCOME] = sum_Y / leaf_size;
    value[COST] = sum_C / leaf_size;
    value[TREATMENT] = sum_W / leaf_size;
    value[INSTRUMENT] = sum_Z / leaf_size;
    value[OUTCOME_INSTRUMENT] = sum_YZ / leaf_size;
    value[COST_INSTRUMENT] = sum_CZ / leaf_size;
    value[TREATMENT_INSTRUMENT] = sum_WZ / leaf_size;
    value[INSTRUMENT_INSTRUMENT] = sum_ZZ / leaf_size;
    value[WEIGHT] = sum_weight / leaf_size;
  }

  return PredictionValues(values, NUM_TYPES);
}

std::vector<std::pair<double, double>> RNatePredictionStrategy::compute_error(
    size_t sample,
    const std::vector<double>& average,
    const PredictionValues& leaf_values,
    const Data& data) const {

  double reduced_form_numerator_out = average.at(OUTCOME_INSTRUMENT) * average.at(WEIGHT)
    - average.at(OUTCOME) * average.at(INSTRUMENT);
  double reduced_form_numerator_cost = average.at(COST_INSTRUMENT) * average.at(WEIGHT)
    - average.at(COST) * average.at(INSTRUMENT);  
  double reduced_form_denominator = average.at(INSTRUMENT_INSTRUMENT) * average.at(WEIGHT)
    - average.at(INSTRUMENT) * average.at(INSTRUMENT);
  double reduced_form_estimate_out = reduced_form_numerator_out / reduced_form_denominator;
  double reduced_form_estimate_cost = reduced_form_numerator_cost / reduced_form_denominator;

  double outcome = data.get_outcome(sample);
  double cost = data.get_cost(sample);
  double instrument = data.get_instrument(sample);

  // To justify the squared residual below as an error criterion in the case of CATE estimation
  // with an unconfounded treatment assignment, see Nie and Wager (2021).
  double residual_out = outcome - (instrument - average.at(INSTRUMENT) / average.at(WEIGHT)) * reduced_form_estimate_out - average.at(OUTCOME) / average.at(WEIGHT);
  double residual_cost = cost - (instrument - average.at(INSTRUMENT) / average.at(WEIGHT)) * reduced_form_estimate_cost - average.at(COST) / average.at(WEIGHT);
  //double error_raw = residual_out * residual_out + residual_cost * residual_cost;
  double residual_full = residual_out + residual_cost;
  double error_raw = residual_full * residual_full;
  // double error_raw = residual_out * residual_out + residual_cost * residual_cost - 2 * residual_out * residual_cost;

  // Estimates the Monte Carlo bias of the raw error via the jackknife estimate of variance.
  size_t num_trees = 0;
  for (size_t n = 0; n < leaf_values.get_num_nodes(); n++) {
    if (leaf_values.empty(n)) {
      continue;
    }
    num_trees++;
  }

  // If the treatment effect estimate is due to less than 5 trees, do not attempt to estimate error,
  // as this quantity is unstable due to non-linearities.
  if (num_trees <= 5) {
    return { std::make_pair<double, double>(NAN, NAN) };
  }

  // Across sample variation:
  // Compute 'leave one tree out' treatment effect estimates, and use them get a jackknife estimate of the excess error.
  // We do this by "decrementing" each of the the averaged (over num_trees) sufficient statistics by one component,
  // leading to the adjustment `(num_trees * "average" - "component")/(num_trees - 1)`.
  double error_bias = 0.0;
  for (size_t n = 0; n < leaf_values.get_num_nodes(); n++) {
    if (leaf_values.empty(n)) {
      continue;
    }
    const std::vector<double>& leaf_value = leaf_values.get_values(n);
    double weight_loto = (num_trees * average.at(WEIGHT) - leaf_value.at(WEIGHT)) / (num_trees - 1);
    double outcome_loto = (num_trees * average.at(OUTCOME) - leaf_value.at(OUTCOME)) / (num_trees - 1);
    double cost_loto = (num_trees * average.at(COST) - leaf_value.at(COST)) / (num_trees - 1);
    double instrument_loto = (num_trees * average.at(INSTRUMENT) - leaf_value.at(INSTRUMENT)) / (num_trees - 1);
    double outcome_instrument_loto = (num_trees * average.at(OUTCOME_INSTRUMENT) - leaf_value.at(OUTCOME_INSTRUMENT)) / (num_trees - 1);
    double cost_instrument_loto = (num_trees * average.at(COST_INSTRUMENT) - leaf_value.at(COST_INSTRUMENT)) / (num_trees - 1);
    double instrument_instrument_loto = (num_trees * average.at(INSTRUMENT_INSTRUMENT) - leaf_value.at(INSTRUMENT_INSTRUMENT)) / (num_trees - 1);

    double reduced_form_numerator_out_loto = outcome_instrument_loto * weight_loto - outcome_loto * instrument_loto;
    double reduced_form_numerator_cost_loto = cost_instrument_loto * weight_loto - cost_loto * instrument_loto;
    double reduced_form_denominator_loto = instrument_instrument_loto * weight_loto - instrument_loto * instrument_loto;
    double reduced_form_estimate_out_loto = reduced_form_numerator_out_loto / reduced_form_denominator_loto;
    double reduced_form_estimate_cost_loto = reduced_form_numerator_cost_loto / reduced_form_denominator_loto;

    double residual_out_loto = outcome - (instrument - instrument_loto / weight_loto) * reduced_form_estimate_out_loto - outcome_loto / weight_loto;
    double residual_cost_loto = cost - (instrument - instrument_loto / weight_loto) * reduced_form_estimate_cost_loto - cost_loto / weight_loto;
    double residual_full_loto = residual_out_loto + residual_cost_loto;
    
    //error_bias += (residual_out_loto - residual_out) * (residual_out_loto - residual_out) + (residual_cost_loto - residual_cost) * (residual_cost_loto - residual_cost);
    //error_bias += (residual_out_loto - residual_out) * (residual_out_loto - residual_out) + (residual_cost_loto - residual_cost) * (residual_cost_loto - residual_cost) -
    //               2 * (residual_out_loto - residual_out) * (residual_cost_loto - residual_cost);
    error_bias += (residual_full_loto - residual_full) * (residual_full_loto - residual_full);
  }

  error_bias *= ((double) (num_trees - 1)) / num_trees;

  double debiased_error = error_raw - error_bias;

  auto output = std::make_pair(debiased_error, error_bias);
  return {output};

}

} // namespace grf
