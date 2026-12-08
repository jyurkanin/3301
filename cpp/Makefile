CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++20 -pthread -Wall
BINS = base60b base60 chunkvar ctxdep dblbylen gpsums grid gridkeys itemreset keyreuse2 keyreuse keyscreen mixsearch ngramrep nullfit nullsearch nullsim pfeed repwords resetsearch search segprofile shatest spellfit stats sumioc transsearch wlfit2 wordpos diffcipher ocr redpara sectest diff29 wordshift chaosim lagauto slipper slipmm wordlag wordlag2 wordlag3 wordkey5 wordlag5d affecho scarrier cumsim spacing spacing2 spacing3 echosrc wordlen rangecount shortlong wlstream breakreal primeblock blockperm asciimap sq1033 sq1033b sqwords wordsums wsumkey wsumkey2 wsumkey3 wsumkey4 wsumkey5 wsumkey6 wsumkey7 wsumkey8 wsumkey9 wsumkey10 magichunt segsame squarestart dbllayer echoctx freqsearch freqsearch2 freqsearch3 rsatest xorblock sqphrase lag5runs l5pattern l5crib l5gate lag56joint e56sim l5words e56dec gridkey jpegaudit jpegtail jpegsplit blockfmt hashhunt blockbook aesblock mirror runeprofile runkeyioc residioc prngdec e56power lrsioc streamdec fillerkind wordcol unitcol lstart lstart2 lstart3 lstart4 glyphwidth runelag combodec dblsrc dbl2word polygraph cellioc tabauto wordtrans dblline dispersion bigseeds segsig infowords infopunct inforune infoperm wordrep keycol sentlen wordkey echofill fillsig marks pairs breaks locperm e56perm lensrc sentset wordauto dblanat fixpt echounit echospace echoany listsrc fullsim echoins sentfp sentfp2 sentfp3 sentfp4 pgselect sfscreen sftrans streamciph sentpos letterlen sumstat sentprime wosearch firstword wospass wosstep fibword probe probeimg wosbooks wordval wordval2 sumkeep wordval3 thecrib sumctl fw2 wlen dblword fillpat insrune
all: $(BINS)
%: %.cpp lp.hpp sha512.hpp e56core.hpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lgmp
clean:
	rm -f $(BINS)

blockfmt: blockfmt.cpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lz

aesblock: aesblock.cpp lp.hpp
	$(CXX) $(CXXFLAGS) -Wno-deprecated-declarations -o $@ $< -lcrypto -lgmp
e56dec: e56dec.cpp lp.hpp sha512.hpp e56core.hpp
	$(CXX) $(CXXFLAGS) -Wno-deprecated-declarations -o $@ $< -lcrypto -lgmp
streamciph: streamciph.cpp lp.hpp e56core.hpp
	$(CXX) $(CXXFLAGS) -Wno-deprecated-declarations -o $@ $< -lcrypto -lgmp -lpthread

wosearch: wosearch.cpp lp.hpp wos.hpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lgmpxx -lgmp

firstword: firstword.cpp lp.hpp wos.hpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lgmp

wospass: wospass.cpp lp.hpp wos.hpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lcrypto

wosstep: wosstep.cpp lp.hpp wos.hpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lgmp

fibword: fibword.cpp lp.hpp wos.hpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lgmp

wosbooks: wosbooks.cpp lp.hpp wos.hpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lgmp

wordval: wordval.cpp lp.hpp wos.hpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lgmp

wordval2: wordval2.cpp lp.hpp wos.hpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lgmp

wordval3: wordval3.cpp lp.hpp wos.hpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lgmp
