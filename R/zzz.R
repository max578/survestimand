# -- Load-time wiring ---------------------------------------------------------
# Register the S7 methods with the base generics and populate the built-in
# method registry. Both run once at namespace load.

.onLoad <- function(libname, pkgname) {
  S7::methods_register()
  .survkit_register_builtins()
  # `S7::method(print, survkit_fit) <- ...` (R/methods.R) creates a local
  # `print` generic that shadows base::print inside this namespace, so a
  # plain NAMESPACE `S3method(print, *)` entry resolved at load time binds
  # against the local generic rather than base's -- the method never
  # dispatches for a caller in another environment. Register explicitly
  # against base's table so print.survkit_refusal is found from anywhere.
  # The same holds for every S3 print method in the package, including
  # print.survkit_triangulation, which 0.1.0 left unregistered (its output
  # printed as a bare list).
  for (cls in .survkit_s3_print_classes) {
    registerS3method("print", cls, get(paste0("print.", cls)),
                     envir = baseenv())
  }
  # The orchestra manifest methods need orchestraManifest, which is optional:
  # register now if it is loaded, otherwise when it loads.
  if (isNamespaceLoaded("orchestraManifest")) {
    .survkit_register_orchestra_methods()
  }
  setHook(packageEvent("orchestraManifest", "onLoad"),
          .survkit_register_orchestra_methods)
  invisible(NULL)
}

# Classes with an S3 print method, registered against base's print in .onLoad.
.survkit_s3_print_classes <- c("survkit_refusal", "survkit_triangulation",
                               "survkit_logrank", "survkit_ph_check",
                               "survkit_contrast", "survkit_simulation")
