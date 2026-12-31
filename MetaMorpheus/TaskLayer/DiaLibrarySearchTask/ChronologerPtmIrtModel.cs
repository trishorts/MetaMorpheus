#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading.Tasks;
using PredictionClients.Koina.AbstractClasses;
using PredictionClients.Koina.SupportedModels.RetentionTimeModels;

namespace TaskLayer;

/// <summary>
/// ChronologerPtm on the Biognosys kit's iRT scale (<see cref="PostSearchAnalysisTask.ChronologerBiognosysIrt"/>), in the shape
/// mzLib's MslLibraryBuilder takes a retention-time model. It runs on this computer: every request is answered here and none is
/// sent to Koina. As mzLib's Prosit2026MetaMorpheusPTM derives from the Koina model it replaces, so does this. A peptide with a
/// modification the model has no slot for gets no time, so the builder counts it as not predicted.
/// </summary>
internal sealed class ChronologerPtmIrtModel(int maxThreads) : Prosit2025iRT40PTM
{
    public override string ModelName => "ChronologerPtm";
    public override int MaxPeptideLength => 50;

    protected override Task<List<PeptideRTPrediction>> AsyncThrottledPredictor(List<RetentionTimePredictionInput> modelInputs)
    {
        if (modelInputs.Any(i => i.SequenceParser is not null))
            throw new NotSupportedException($"{ModelName} reads mzLib full sequences only.");
        var irts = PostSearchAnalysisTask.ChronologerBiognosysIrt(modelInputs.Select(i => i.FullSequence).ToList(), maxThreads);
        ModelInputs = modelInputs;
        ValidInputsMask = irts.Select(double.IsFinite).ToArray();
        Predictions = modelInputs.Select((input, i) => new PeptideRTPrediction(input.FullSequence, input.FullSequence,
            ValidInputsMask[i] ? irts[i] : null, IsIndexedRetentionTimeModel)).ToList();
        return Task.FromResult(Predictions);
    }
}
