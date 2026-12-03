# -- Load-time wiring ---------------------------------------------------------
# Register the S7 methods with the base generics and populate the built-in
# method registry. Both run once at namespace load.

.onLoad <- function(libname, pkgname) {
  S7::methods_register()
  .sest_register_builtins()
  # `S7::method(print, sest_fit) <- ...` (R/methods.R) creates a local
  # `print` generic that shadows base::print inside this namespace, so a
  # plain NAMESPACE `S3method(print, *)` entry resolved at load time binds
  # against the local generic rather than base's -- the method never
  # dispatches for a caller in another environment. Register explicitly
  # against base's table so print.sest_refusal is found from anywhere.
  # The same holds for every S3 print method in the package.
  for (cls in .sest_s3_print_classes) {
    registerS3method("print", cls, get(paste0("print.", cls)),
                     envir = baseenv())
  }
  # The orchestra manifest methods need orchestraManifest, which is optional:
  # register now if it is loaded, otherwise when it loads.
  if (isNamespaceLoaded("orchestraManifest")) {
    .sest_register_orchestra_methods()
  }
  setHook(packageEvent("orchestraManifest", "onLoad"),
          .sest_register_orchestra_methods)
  invisible(NULL)
}

# Classes with an S3 print method, registered against base's print in .onLoad.
.sest_s3_print_classes <- c("sest_refusal", "sest_logrank",
                            "sest_ph_check", "sest_contrast",
                            "sest_simulation")
