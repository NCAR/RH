/* ------- file: -------------------------- layout.c ----------------

	   The layout of the structs of <rh/rh.h> as this compiler has it
	   (Q-90): for every struct its size, and for every member its
	   offset and size, one line each. tests/python/test_layout.py
	   compares them with the ctypes mirror of python/rh/_capi.py.
	   Compiled with -I include and nothing else, and not linked with
	   the library.

	   --------------------------                      ----------RH-- */

#include <stddef.h>
#include <stdio.h>

#include <rh/rh.h>

#define STRUCT(t)    printf("%s size %zu\n", #t, sizeof(t))
#define ENUMSIZE(t)  printf("enum %s %zu\n", #t, sizeof(t))
#define CONST(c)     printf("const %s %lld\n", #c, (long long) (c))
#define MEMBER(t, f) printf("%s.%s %zu %zu\n", #t, #f, offsetof(t, f), sizeof(((t *) 0)->f))

int main(void)
{
	STRUCT(rh_error);
	MEMBER(rh_error, code);
	MEMBER(rh_error, where);
	MEMBER(rh_error, message);

	STRUCT(rh_env_desc);
	MEMBER(rh_env_desc, size);
	MEMBER(rh_env_desc, nthreads);
	MEMBER(rh_env_desc, log);
	MEMBER(rh_env_desc, log_data);
	MEMBER(rh_env_desc, stop);
	MEMBER(rh_env_desc, stop_data);

	STRUCT(rh_model_info);
	MEMBER(rh_model_info, size);
	MEMBER(rh_model_info, nspect);
	MEMBER(rh_model_info, nrays);
	MEMBER(rh_model_info, nactive);
	MEMBER(rh_model_info, flags);
	MEMBER(rh_model_info, mu);
	MEMBER(rh_model_info, wmu);

	STRUCT(rh_atmos_desc);
	MEMBER(rh_atmos_desc, size);
	MEMBER(rh_atmos_desc, ndep);
	MEMBER(rh_atmos_desc, id);
	MEMBER(rh_atmos_desc, scale);
	MEMBER(rh_atmos_desc, depth);
	MEMBER(rh_atmos_desc, gravity);
	MEMBER(rh_atmos_desc, T);
	MEMBER(rh_atmos_desc, ne);
	MEMBER(rh_atmos_desc, vel);
	MEMBER(rh_atmos_desc, vturb);
	MEMBER(rh_atmos_desc, nH);
	MEMBER(rh_atmos_desc, B);
	MEMBER(rh_atmos_desc, gamma);
	MEMBER(rh_atmos_desc, chi);
	MEMBER(rh_atmos_desc, itop);
	MEMBER(rh_atmos_desc, itop_nspect);
	MEMBER(rh_atmos_desc, itop_nrays);

	STRUCT(rh_solve_params);
	MEMBER(rh_solve_params, size);
	MEMBER(rh_solve_params, n_max_iter);
	MEMBER(rh_solve_params, iter_limit);

	STRUCT(rh_solve_info);
	MEMBER(rh_solve_info, size);
	MEMBER(rh_solve_info, outcome);
	MEMBER(rh_solve_info, converged);
	MEMBER(rh_solve_info, niter);
	MEMBER(rh_solve_info, last_change);
	MEMBER(rh_solve_info, seconds);
	MEMBER(rh_solve_info, n_sweeps);
	MEMBER(rh_solve_info, n_formal);

	STRUCT(rh_stage_time);
	MEMBER(rh_stage_time, name);
	MEMBER(rh_stage_time, level);
	MEMBER(rh_stage_time, count);
	MEMBER(rh_stage_time, wall);
	MEMBER(rh_stage_time, cpu);

	STRUCT(rh_solver_stats_t);
	MEMBER(rh_solver_stats_t, size);
	MEMBER(rh_solver_stats_t, n_stage);
	MEMBER(rh_solver_stats_t, n_stage_dropped);
	MEMBER(rh_solver_stats_t, niter);
	MEMBER(rh_solver_stats_t, n_sweeps);
	MEMBER(rh_solver_stats_t, n_formal);
	MEMBER(rh_solver_stats_t, n_rates);
	MEMBER(rh_solver_stats_t, n_rates_lu);
	MEMBER(rh_solver_stats_t, n_background);
	MEMBER(rh_solver_stats_t, background_seconds);
	MEMBER(rh_solver_stats_t, stage);

	STRUCT(rh_synth_request);
	MEMBER(rh_synth_request, size);
	MEMBER(rh_synth_request, stokes_full);
	MEMBER(rh_synth_request, mu);
	MEMBER(rh_synth_request, n_mu);
	MEMBER(rh_synth_request, I);
	MEMBER(rh_synth_request, Q);
	MEMBER(rh_synth_request, U);
	MEMBER(rh_synth_request, V);

	STRUCT(rh_spectrum);
	MEMBER(rh_spectrum, size);
	MEMBER(rh_spectrum, nspect);
	MEMBER(rh_spectrum, nrays);
	MEMBER(rh_spectrum, lambda);
	MEMBER(rh_spectrum, I);
	MEMBER(rh_spectrum, Q);
	MEMBER(rh_spectrum, U);
	MEMBER(rh_spectrum, V);
	MEMBER(rh_spectrum, stokes);

	STRUCT(rh_array);
	MEMBER(rh_array, size);
	MEMBER(rh_array, data);
	MEMBER(rh_array, ndim);
	MEMBER(rh_array, shape);

	/* the enumerations are plain ints in the ctypes mirror */
	ENUMSIZE(rh_status);
	ENUMSIZE(rh_stop_point);
	ENUMSIZE(rh_stop_request);
	ENUMSIZE(rh_scale);
	ENUMSIZE(rh_start);
	ENUMSIZE(rh_outcome);
	ENUMSIZE(rh_quantity);

	/* the constants */
	CONST(RH_OK);
	CONST(RH_E_INPUT);
	CONST(RH_E_DATA);
	CONST(RH_E_NUMERIC);
	CONST(RH_E_TRIAL);
	CONST(RH_E_NOMEM);
	CONST(RH_E_STOPPED);
	CONST(RH_E_STATE);
	CONST(RH_E_INTERNAL);
	CONST(RH_STOP_BOUNDARY);
	CONST(RH_STOP_BETWEEN_G);
	CONST(RH_STOP_IN_SWEEP);
	CONST(RH_RUN);
	CONST(RH_STOP_AT_BOUNDARY);
	CONST(RH_STOP_NOW);
	CONST(RH_LOG_MESSAGE);
	CONST(RH_LOG_WARNING);
	CONST(RH_LOG_ERROR);
	CONST(RH_MODEL_MOVING);
	CONST(RH_MODEL_POLARIZED);
	CONST(RH_SCALE_COLUMN_MASS);
	CONST(RH_SCALE_TAU500);
	CONST(RH_SCALE_HEIGHT);
	CONST(RH_ID_SIZE);
	CONST(RH_KEEP_FOR_WARM);
	CONST(RH_START_COLD);
	CONST(RH_START_WARM);
	CONST(RH_OUTCOME_NOT_RUN);
	CONST(RH_OUTCOME_CONVERGED);
	CONST(RH_OUTCOME_LIMIT);
	CONST(RH_OUTCOME_STOPPED);
	CONST(RH_OUTCOME_FAILED);
	CONST(RH_Q_WAVELENGTH);
	CONST(RH_Q_INTENSITY);
	CONST(RH_Q_STOKES_Q);
	CONST(RH_Q_STOKES_U);
	CONST(RH_Q_STOKES_V);
	CONST(RH_Q_J);
	CONST(RH_STAGE_NAME_LENGTH);
	CONST(RH_STATS_MAX_STAGES);
	CONST(RH_Q_POPULATION);
	CONST(RH_Q_POPULATION_LTE);
	CONST(RH_Q_ELECTRON_DENSITY);

	return 0;
}

/* ------- end ---------------------------- layout.c ---------------- */
