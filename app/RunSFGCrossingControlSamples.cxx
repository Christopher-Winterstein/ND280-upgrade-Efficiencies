#include "sfgCrossingControlSamples.hxx"
#include "AnalysisLoop.hxx"

int main(int argc, char *argv[]){
  sfgCrossingControlSamples* ana = new sfgCrossingControlSamples();
  AnalysisLoop loop(ana, argc, argv); 
  loop.Execute();
}
