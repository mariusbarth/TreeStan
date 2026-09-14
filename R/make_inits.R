
#' @keywords internal

make_mpt_inits <- function(
    standata
    , n_chains
    , trial_level = FALSE
    , do_lm = FALSE
) {

  lapply(
    seq_len(n_chains)
    , FUN = function(chain_id) {

      with(
        standata
        , {

          init <- list(
            beta = array(
              runif(n_beta, -1, 1)
              , dim = n_beta
            )
          )

          if(trial_level) {

            if(n_re > 0L) {

              init$re_raw <- matrix(
                runif(n_re * n_groups, -.5, .5)
                , nrow = n_re
                , ncol = n_groups
              )

              init$re_sigma <- array(
                runif(n_re, .1, .8)
                , dim = n_re
              )
            }

          } else {

            init$sigma <- array(
              runif(n_free_params, .1, .8)
              , dim = n_free_params
            )
          }

          if(do_lm) {

            init$lm_alpha_tilde <- array(
              runif(n_lm_alpha, -1, 1)
              , dim = n_lm_alpha
            )

            init$lm_beta <- array(
              runif(n_lm_beta, -1, 1)
              , dim = n_lm_beta
            )

            init$lm_sigma <- array(runif(1L, .2, 1), dim = 1L)

            if(trial_level && n_lm_re > 0L) {

              init$lm_re_raw <- matrix(
                runif(n_lm_re * n_lm_groups, -.5, .5)
                , nrow = n_lm_re
                , ncol = n_lm_groups
              )

              init$lm_re_sigma <- array(
                runif(n_lm_re, .1, .8)
                , dim = n_lm_re
              )
            }
          }

          init
        }
      )
    }
  )
}
