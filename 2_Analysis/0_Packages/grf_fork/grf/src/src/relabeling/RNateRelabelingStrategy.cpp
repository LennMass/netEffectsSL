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

#include "commons/utility.h"
#include "relabeling/RNateRelabelingStrategy.h"

namespace grf {

RNateRelabelingStrategy::RNateRelabelingStrategy():
  reduced_form_weight(0) {}

RNateRelabelingStrategy::RNateRelabelingStrategy(double reduced_form_weight):
  reduced_form_weight(reduced_form_weight) {}

bool RNateRelabelingStrategy::relabel(
    const std::vector<size_t>& samples,
    const Data& data,
    Eigen::ArrayXXd& responses_by_sample) const {

  // Prepare the relevant averages.
  double sum_weight = 0.0;

  double total_outcome = 0.0;
  double total_cost = 0.0;
  double total_treatment = 0.0;
  double total_instrument = 0.0;

  for (size_t sample : samples) {
    double weight = data.get_weight(sample);
    total_outcome += weight * data.get_outcome(sample);
    total_cost += weight * data.get_cost(sample);
    total_treatment += weight * data.get_treatment(sample);
    total_instrument += weight * data.get_instrument(sample);
    sum_weight += weight;
  }

  if (std::abs(sum_weight) <= 1e-16) {
    return true;
  }

  double average_outcome = total_outcome / sum_weight;
  double average_cost = total_cost / sum_weight;
  double average_treatment = total_treatment / sum_weight;
  double average_instrument = total_instrument / sum_weight;
  double average_regularized_instrument = (1 - reduced_form_weight) * average_instrument
                                          + reduced_form_weight * average_treatment;

  // Calculate the treatment effect.
  double numerator_outcome = 0.0;
  double numerator_cost = 0.0;
  double denominator = 0.0;

  for (size_t sample : samples) {
    double weight = data.get_weight(sample);
    double outcome = data.get_outcome(sample);
    double cost = data.get_cost(sample);
    double treatment = data.get_treatment(sample);
    double instrument = data.get_instrument(sample);
    double regularized_instrument = (1 - reduced_form_weight) * instrument
                                    + reduced_form_weight * treatment;

    numerator_outcome += weight * (regularized_instrument - average_regularized_instrument) * (outcome - average_outcome);
    numerator_cost += weight * (regularized_instrument - average_regularized_instrument) * (cost - average_cost);
    denominator += weight * (regularized_instrument - average_regularized_instrument) * (treatment - average_treatment);
  }

  if (equal_doubles(denominator, 0.0, 1.0e-10)) {
    return true;
  }

  double local_average_treatment_effect = numerator_outcome / denominator;
  double local_average_cost_effect = numerator_cost / denominator;

  // Estimate the sample variances
  double score_Y_sum = 0.0;
  double score_C_sum = 0.0;
  double W_denum = 0.0;
  double score_Y_diff_sum = 0.0; 
  double score_C_diff_sum = 0.0;
  double count_sample = 0.0;

  for (size_t sample : samples) {
    double response_outcome = data.get_outcome(sample);
    double response_cost = data.get_cost(sample);
    double treatment = data.get_treatment(sample);
  
    // Local scores to get beta and gamma
    double score_Y = (treatment - average_treatment) * (response_outcome - average_outcome) - 
                       local_average_treatment_effect * (treatment - average_treatment) * (treatment - average_treatment); // - local_average_treatment_effect;
    score_Y_sum += score_Y; // beta

    double score_C = (treatment - average_treatment) * (response_cost - average_cost) - 
                       local_average_cost_effect * (treatment - average_treatment) * (treatment - average_treatment);
    score_C_sum += score_C; // gamma
    
    //W_denum += (treatment - average_treatment) * (treatment - average_treatment);
  }

  for (size_t sample : samples) {
    double response_outcome = data.get_outcome(sample);
    double response_cost = data.get_cost(sample);
    double treatment = data.get_treatment(sample); 


    // Local differences
    double score_Y = (treatment - average_treatment) * (response_outcome - average_outcome) - 
                       local_average_treatment_effect * (treatment - average_treatment) * (treatment - average_treatment); 
    double score_Y_diff = (score_Y - score_Y_sum)*(score_Y - score_Y_sum);
    score_Y_diff_sum += score_Y_diff;

    double score_C = (treatment - average_treatment) * (response_cost - average_cost) - 
                       local_average_cost_effect * (treatment - average_treatment) * (treatment - average_treatment);
    double score_C_diff = (score_C - score_C_sum)*(score_C - score_C_sum);
    score_C_diff_sum += score_C_diff;

    count_sample += 1;

  }

  // Local variances for convex combination of effects
  double var_Y = score_Y_diff_sum / count_sample;  
  double var_C = score_C_diff_sum / count_sample;
  //double var_C = (score_C_sum) / ( W_denum * W_denum);
    
  // Variance weights
  double lambda = 1 - var_Y /(var_Y + var_C);

  // Sample responses
  for (size_t sample : samples) {
    double response_outcome = data.get_outcome(sample);
    double response_cost = data.get_cost(sample);
    double treatment = data.get_treatment(sample);
    double instrument = data.get_instrument(sample);
    double regularized_instrument = (1 - reduced_form_weight) * instrument + reduced_form_weight * treatment;

    // sample responses
    double residual = (response_outcome - average_outcome) - lambda * local_average_treatment_effect * (treatment - average_treatment) +
                      (response_cost - average_cost) - (1 - lambda) * local_average_cost_effect * (treatment - average_treatment);
    responses_by_sample(sample, 0) = (regularized_instrument - average_regularized_instrument) * residual;
  }
  return false;
}

} // namespace grf
