// x13r glue code. Not part of the Census Bureau source.
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

// On Windows, x13_run() starts X-13 with system2().
#ifndef _WIN32
#include <errno.h>
#include <fcntl.h>
#include <spawn.h>
#include <string.h>
#include <sys/wait.h>

extern char **environ;

// Runs `program` with `args` in a new process and waits for it to end. Its
// stdout and stderr go to the file `console`, and its stdin is empty. Returns
// the exit status, or minus the signal number if a signal ended the process.
SEXP x13r_run(SEXP program, SEXP args, SEXP console) {
  R_xlen_t n = XLENGTH(args);
  char **argv = (char **) R_alloc(n + 2, sizeof(char *));
  argv[0] = (char *) CHAR(STRING_ELT(program, 0));
  for (R_xlen_t i = 0; i < n; i++) {
    argv[i + 1] = (char *) CHAR(STRING_ELT(args, i));
  }
  argv[n + 1] = NULL;

  posix_spawn_file_actions_t actions;
  posix_spawn_file_actions_init(&actions);
  posix_spawn_file_actions_addopen(&actions, 0, "/dev/null", O_RDONLY, 0);
  posix_spawn_file_actions_addopen(&actions, 1, CHAR(STRING_ELT(console, 0)),
                                   O_WRONLY | O_CREAT | O_TRUNC, 0644);
  posix_spawn_file_actions_adddup2(&actions, 1, 2);
  pid_t pid;
  int failed = posix_spawn(&pid, argv[0], &actions, NULL, argv, environ);
  posix_spawn_file_actions_destroy(&actions);
  if (failed) error("%s", strerror(failed));

  int status;
  while (waitpid(pid, &status, 0) < 0) {
    if (errno != EINTR) error("Lost track of X-13: %s", strerror(errno));
  }
  return ScalarInteger(WIFSIGNALED(status) ? -WTERMSIG(status)
                                           : WEXITSTATUS(status));
}
#endif

static const R_CallMethodDef call_methods[] = {
#ifndef _WIN32
  {"x13r_run", (DL_FUNC) &x13r_run, 3},
#endif
  {NULL, NULL, 0}
};

void R_init_x13r(DllInfo *dll) {
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
