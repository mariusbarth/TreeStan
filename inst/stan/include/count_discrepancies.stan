// Descriptive count discrepancies; -1 denotes an unavailable output.
real count_cohen_w(real t1, int n, real total_responses) {
  if (total_responses <= 0) return -1;
  return sqrt(n * t1 / total_responses);
}

// Order: overall, diagonal, off-diagonal. Each upper-triangle entry is used once.
vector count_covariance_rms(matrix sample_covariance, matrix expected_covariance,
                            vector inverse_sd) {
  int n_categories = rows(expected_covariance);
  int n_diag = 0;
  int n_off = 0;
  real diag_ss = 0;
  real off_ss = 0;
  vector[3] result = rep_vector(-1.0, 3);
  for (j in 1:n_categories) {
    if (expected_covariance[j, j] > 0) {
      diag_ss += square((sample_covariance[j, j] - expected_covariance[j, j])
                        * inverse_sd[j] * inverse_sd[j]);
      n_diag += 1;
      if (j < n_categories) {
        for (k in (j + 1):n_categories) {
          if (expected_covariance[k, k] > 0) {
            off_ss += square((sample_covariance[j, k] - expected_covariance[j, k])
                             * inverse_sd[j] * inverse_sd[k]);
            n_off += 1;
          }
        }
      }
    }
  }
  if (n_diag > 0) {
    result[1] = sqrt((diag_ss + off_ss) / (n_diag + n_off));
    result[2] = sqrt(diag_ss / n_diag);
  }
  if (n_off > 0) result[3] = sqrt(off_ss / n_off);
  return result;
}
