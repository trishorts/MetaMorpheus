#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading.Tasks;
using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.Chronologer;
using Omics;
using Omics.SequenceConversion;
using PredictionClients.Koina.AbstractClasses;
using PredictionClients.Koina.SupportedModels.RetentionTimeModels;

namespace TaskLayer;

/// <summary>
/// mzLib's ChronologerPtm, on the Biognosys kit's iRT scale, in the shape mzLib's MslLibraryBuilder takes a retention-time
/// model. It runs on this computer: every request is answered here and none is sent to Koina. As mzLib's
/// Prosit2026MetaMorpheusPTM derives from the Koina model it replaces, so does this.
/// </summary>
/// <remarks>
/// A modification the model has no slot for gets no time (ReturnNull), so the builder counts the peptide as not predicted.
/// Left to its default, Chronologer would drop the modification and give the unmodified peptide's time as if it were the answer.
/// </remarks>
internal sealed class ChronologerPtmIrtModel(int maxThreads) : Prosit2025iRT40PTM
{
    public override string ModelName => "ChronologerPtm";
    public override int MaxPeptideLength => 50;
    public override int MinPeptideLength => 7;

    /// <summary>The iRT of each mzLib full sequence, in order; NaN where the model has none.</summary>
    public IReadOnlyList<double> PredictIrt(IReadOnlyList<string> fullSequences)
    {
        using var predictor = ChronologerRetentionTimePredictor.CreatePtmOnIrtScale(SequenceConversionHandlingMode.ReturnNull);
        return predictor.PredictRetentionTimeEquivalents(fullSequences.Select(s => (IRetentionPredictable)new SequenceOnly(s)).ToList(), maxThreads)
            .Select(p => p.PredictedValue is double irt && double.IsFinite(irt) ? irt : double.NaN).ToList();
    }

    protected override Task<List<PeptideRTPrediction>> AsyncThrottledPredictor(List<RetentionTimePredictionInput> modelInputs)
    {
        if (modelInputs.Any(i => i.SequenceParser is not null))
            throw new NotSupportedException($"{ModelName} reads mzLib full sequences only.");
        var irts = PredictIrt(modelInputs.Select(i => i.FullSequence).ToList());
        ModelInputs = modelInputs;
        ValidInputsMask = irts.Select(double.IsFinite).ToArray();
        Predictions = modelInputs.Select((input, i) => new PeptideRTPrediction(input.FullSequence, input.FullSequence,
            ValidInputsMask[i] ? irts[i] : null, IsIndexedRetentionTimeModel)).ToList();
        return Task.FromResult(Predictions);
    }

    /// <summary>A peptide as the predictor needs it: only its sequences.</summary>
    private sealed class SequenceOnly(string fullSequence) : IRetentionPredictable
    {
        public string FullSequence => fullSequence;
        public string BaseSequence { get; } = IBioPolymerWithSetMods.GetBaseSequenceFromFullSequence(fullSequence);
        public string FullSequenceWithMassShifts => fullSequence;
        public double MonoisotopicMass => 0;
    }
}
