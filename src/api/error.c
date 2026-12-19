/* ------- file: -------------------------- error.c -----------------

	   Errors of the public API (Q-87 b): the record of the core
	   (rh->error) copied, truncated, into the caller's rh_error, the
	   errors of the API's own argument checks, and the log hook of an
	   env.

	   --------------------------                      ----------RH-- */

#define _POSIX_C_SOURCE 200809L
#include <locale.h>
#include <stdarg.h>
#include <stdio.h>
#include <string.h>

#include "api.h"

static void put(char *dst, size_t size, const char *src)
{
	size_t n = (src == NULL) ? 0 : strlen(src);

	if (n >= size) n = size - 1;
	if (n > 0) memcpy(dst, src, n);
	dst[n] = '\0';
}

rh_status apiOk(rh_error *err)
{
	if (err != NULL) {
		err->code     = RH_OK;
		err->where[0] = err->message[0] = '\0';
	}
	return RH_OK;
}

rh_status apiFail(rh_error *err, rh_status code, const char *where, const char *format, ...)
{
	if (err != NULL) {
		va_list ap;

		err->code = code;
		put(err->where, sizeof(err->where), where);
		va_start(ap, format);
		vsnprintf(err->message, sizeof(err->message), format, ap);
		va_end(ap);
	}
	return code;
}

rh_status apiFromState(rh_error *err, RHState *rh, rh_status status, const char *where)
{
	if (status == RH_OK) return apiOk(err);
	if (err != NULL) {
		const ErrorState *e = &rh->error;

		err->code = (e->code != RH_OK) ? e->code : status;
		if (err->code == RH_E_TRIAL) err->code = RH_E_NUMERIC; /* a trial step of a solver that did not hold: never returned */
		put(err->where, sizeof(err->where), (e->routine != NULL) ? e->routine : where);
		put(err->message, sizeof(err->message), (e->message != NULL && e->message[0] != '\0') ? e->message : "(no message recorded)");
		status = err->code;
	} else if (rh->error.code != RH_OK) {
		status = rh->error.code;
	}
	return (status == RH_E_TRIAL) ? RH_E_NUMERIC : status;
}

void apiLocaleEnter(ApiLocale *l)
{
	locale_t c = newlocale(LC_ALL_MASK, "C", (locale_t) 0);

	l->c   = (void *) c;
	l->old = (c != (locale_t) 0) ? (void *) uselocale(c) : NULL;
}

void apiLocaleLeave(ApiLocale *l)
{
	if (l->c != NULL) {
		uselocale((locale_t) l->old);
		freelocale((locale_t) l->c);
	}
}

const char *rh_status_name(rh_status status)
{
	switch (status) {
	case RH_OK: return "RH_OK";
	case RH_E_INPUT: return "RH_E_INPUT";
	case RH_E_DATA: return "RH_E_DATA";
	case RH_E_NUMERIC: return "RH_E_NUMERIC";
	case RH_E_TRIAL: return "RH_E_TRIAL";
	case RH_E_NOMEM: return "RH_E_NOMEM";
	case RH_E_STOPPED: return "RH_E_STOPPED";
	case RH_E_STATE: return "RH_E_STATE";
	case RH_E_INTERNAL: return "RH_E_INTERNAL";
	}
	return "RH_E_UNKNOWN";
}

/* --- The hook of the core calls the env's function with the
	   levels of the public header; no function: nothing is written -- */

static void relay(void *data, int level, const char *tag, const char *fragment)
{
	const rh_env *env = (const rh_env *) data;

	if (env != NULL && env->log != NULL)
		env->log(env->log_data, (level == MESSAGE) ? RH_LOG_MESSAGE : (level == WARNING) ? RH_LOG_WARNING
																						 : RH_LOG_ERROR,
				 tag, fragment);
}

void apiSetLoader(RHState *rh, const rh_env *env)
{
	/* --- Copied, not pointed to: the env is the caller's for the length of a create call -- */

	rh->loader.load    = (env != NULL) ? env->load : NULL;
	rh->loader.release = (env != NULL) ? env->release : NULL;
	rh->loader.user    = (env != NULL) ? env->load_data : NULL;
}

void apiSetLog(RHState *rh, const rh_env *env)
{
	rh->logHook.fn   = relay;
	rh->logHook.data = (void *) env;
}
