# Errors, warnings and messages (R conditions) ----------------------------------
#
# The package signals its own errors, warnings and messages with the three
# helpers below, so that code using it (and the package itself: the draws,
# the diagnosis and the sensitivity tools) can react to a kind of failure
# rather than to the wording of a message.
#
# Each helper takes a `kind`, a short name that becomes the condition class
# "deconflate_<kind>" (see the tables below), and named values in `...`
# that travel with the condition, e.g. the rows or terms the message is
# about. The kinds are listed for users in ?deconflate-package (section
# "Errors, warnings and messages"); the two lists must agree.

# Kinds of errors, with their classes. Every error also has the class
# "deconflate_error".
error_kinds <- c(
  input = "deconflate_invalid_input",            # an argument, table, row or value that is not valid
  input_problems = "deconflate_input_problems",  # the checks of dc_read_inputs() found errors
  infeasible = "deconflate_infeasible",          # no population can have these inputs
  singular = "deconflate_singular",              # the rows do not determine the quantity sought
  nonconvergence = "deconflate_nonconvergence",  # a numerical procedure did not converge
  unsupported = "deconflate_unsupported",        # a combination of inputs the model does not handle
  nonfinite = "deconflate_nonfinite"             # a result that is not finite
)

# Kinds of warnings ("deconflate_warning" as well).
warning_kinds <- c(
  sign_change = "deconflate_sign_change",
  nonfinite = "deconflate_nonfinite_warning",
  nonconvergence = "deconflate_nonconvergence",
  incomplete_allocation = "deconflate_incomplete_allocation",
  constraint = "deconflate_constraint"
)

# Kinds of messages ("deconflate_message" as well).
message_kinds <- c(input_notes = "deconflate_input_notes")

# The classes of a condition of the given kind, most specific first.
kind_classes <- function(kind, table, base) {
  if (is.null(kind)) return(base)
  cls <- table[[kind]]
  # The problems found in input tables are also invalid input.
  if (identical(kind, "input_problems")) cls <- c(cls, error_kinds[["input"]])
  unname(c(cls, base))
}

# Stop with an error of the given kind.
dc_stop <- function(kind, msg, ...) {
  cond <- errorCondition(msg, ..., class = kind_classes(kind, error_kinds, "deconflate_error"), call = NULL)
  stop(cond)
}

# Warn with a warning of the given kind.
dc_warn <- function(kind, msg, ...) {
  cond <- warningCondition(msg, ..., class = kind_classes(kind, warning_kinds, "deconflate_warning"), call = NULL)
  warning(cond)
}

# Show a message. The condition is built by hand, like simpleMessage(), so
# that it can carry fields; message() adds no newline to a condition
# object, so one is added here.
dc_note <- function(msg, ..., kind = NULL) {
  cls <- c(kind_classes(kind, message_kinds, "deconflate_message"), "message", "condition")
  cond <- structure(list(message = paste0(msg, "\n"), call = NULL, ...), class = cls)
  message(cond)
}

# The kind of a failure caught by tryCatch(), as a short label for tables of
# rejected draws or failed runs: the kind of a package error ("invalid_input"
# for input errors), else "error".
failure_kind <- function(cond) {
  labels <- c(infeasible = "infeasible", singular = "singular", nonconvergence = "nonconvergence",
              unsupported = "unsupported", nonfinite = "nonfinite", input = "invalid_input")
  found <- vapply(names(labels), function(k) inherits(cond, error_kinds[[k]]), logical(1))
  if (any(found)) labels[[which(found)[1]]] else "error"
}

# An argument with a fixed set of values: like match.arg(), but an invalid
# value is an input error that names the argument and the values allowed.
# Without `choices`, the values are those of the argument's default in the
# calling function.
arg_choice <- function(arg, choices, several_ok = FALSE, name = deparse(substitute(arg))) {
  if (missing(choices)) {
    caller <- sys.function(sys.parent())
    choices <- eval(formals(caller)[[name]], envir = parent.frame())
  }
  picked <- try(match.arg(arg, choices, several.ok = several_ok), silent = TRUE)
  if (inherits(picked, "try-error")) {
    allowed <- paste0("'", choices, "'", collapse = ", ")
    dc_stop("input", sprintf("`%s` takes %s of: %s.", name, if (several_ok) "one or more" else "one", allowed))
  }
  picked
}

# The root of `f` in `interval` (uniroot()); when uniroot() finds none, an
# error of the given kind with `msg` and the fields in `...`.
root_or_stop <- function(f, interval, kind, msg, ..., tol, extend = "no", maxiter = 1000L) {
  r <- try(stats::uniroot(f, interval, tol = tol, extendInt = extend, maxiter = maxiter), silent = TRUE)
  if (inherits(r, "try-error")) dc_stop(kind, msg, ...)
  r$root
}
