prefix=/usr

all:
	cd src && make && cd ..

install:
	install -m755 -d $(prefix)/share/doc/alis/examples
	install -m644 docs/changelog $(prefix)/share/doc/alis/
	install -m644 LICENSE $(prefix)/share/doc/alis/copyright
	install -m644 README.md docs/manual*.md tools/dffit.ipynb $(prefix)/share/doc/alis/
	install -m644 examples/*.c $(prefix)/share/doc/alis/examples/
	install -m644 src/libalis.* $(prefix)/lib/
	install -m644 src/alis*.h $(prefix)/include/
	install -m755 bin/alis bin/alisp $(prefix)/bin/

uninstall:
	rm -f $(prefix)/bin/alis*
	rm -f $(prefix)/include/alis*.h
	rm -f $(prefix)/lib/libalis.*
	rm -fr $(prefix)/share/doc/alis
	
clean:
	cd src && make clean && cd ..
	rm -fr examples/*[\ -bd-~] examples/*[\ -\-0-~]c

cleanexamples:
	rm -fr examples/*[\ -bd-~] examples/*[\ -\-0-~]c
