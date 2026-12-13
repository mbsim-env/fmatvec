# this is the default doxy_template dir. We only used another dir for fmatvec
# since for fmatvec it may not installed yet
fmatvec_share_dir ?= $(prefix)/share/fmatvec
# cmake is used to run the portable MathJax check (works also on Windows)
fmatvec_cmake ?= cmake

doxytempl.all: doxyfile
	rm -rf html
	$(doxygen) doxyfile
	$(fmatvec_cmake) -P $(fmatvec_share_dir)/checkHtml/checkMathJax.cmake html
doxytempl.clean:
	rm -rf html
doxytempl.install:
	mkdir -p $(datadir)/doc/$(PACKAGE)
	cp -r html/* $(datadir)/doc/$(PACKAGE)/.
doxytempl.uninstall:
	rm -rf $(datadir)/doc/$(PACKAGE)
