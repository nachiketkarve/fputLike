all: standards state fputAGPNorm fputAGPNormAvg test spectralFunction

standards: src/standards.cpp include/standards.hpp include/eigenClasses.hpp
	g++ -c src/standards.cpp -o lib/standards.o -O3 -I./../Libraries/json/include -I./../Libraries/eigen -I./include

state: src/state.cpp include/state.hpp include/eigenClasses.hpp include/standards.hpp
	g++ -c src/state.cpp -o lib/state.o -O3 -I./../Libraries/json/include -I./../Libraries/eigen -I./include

fputAGPNorm: src/fputAGPNorm.cpp include/fputPeriodic.hpp
	g++ -c src/fputAGPNorm.cpp -o lib/fputAGPNorm.o -O3 -I./../Libraries/json/include -I./../Libraries/eigen -I./include
	g++ -o _fputAGPNorm.out -O3 lib/fputAGPNorm.o lib/state.o lib/standards.o

fputAGPNormAvg: src/fputAGPNormAvg.cpp include/fputPeriodic.hpp
	g++ -c src/fputAGPNormAvg.cpp -o lib/fputAGPNormAvg.o -O3 -I./../Libraries/json/include -I./../Libraries/eigen -I./include
	g++ -o _fputAGPNormAvg.out -O3 lib/fputAGPNormAvg.o lib/state.o lib/standards.o

test: src/test.cpp include/fputPeriodic.hpp
	g++ -c src/test.cpp -o lib/test.o -O3 -I./../Libraries/json/include -I./../Libraries/eigen -I./include
	g++ -o _test.out -O3 lib/test.o lib/state.o lib/standards.o

spectralFunction: src/spectralFunction.cpp include/fputPeriodic.hpp
	g++ -c src/spectralFunction.cpp -o lib/spectralFunction.o -O3 -I./../Libraries/json/include -I./../Libraries/eigen -I./include
	g++ -o _spectralFunction.out -O3 lib/spectralFunction.o lib/state.o lib/standards.o
