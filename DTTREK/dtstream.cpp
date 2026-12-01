#include "EigerStreamPipeline.h"

int main(int argc, char* argv[])
{
    return dtrek::eiger::nRunStreamCli(argc, argv, dtrek::eiger::eStreamAnalysisMode::Rank);
}
