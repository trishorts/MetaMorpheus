#nullable enable
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using EngineLayer.DiaLibrarySearch;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using Readers.SpectralLibrary;
using TaskLayer;

namespace Test.DiaLibrarySearch;

/// <summary>
/// A DIA task's quantities across runs: traces in, amounts out. mzLib's tests hold the two methods to account; these hold what the
/// task adds: the store on disk, which runs and precursors have a say, the scale, and what a blank means.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class DiaCrossRunQuantitiesTests
{
    private const int Side = CrossRunSignals.ScansEachSide;
    private static readonly DiaLibrarySearchParameters Parameters = new();
    private string _directory = "";
    private MslLibrary _library = null!;

    [SetUp]
    public void SetUp()
    {
        _directory = Path.Combine(TestContext.CurrentContext.TestDirectory, "DiaCrossRunQuantitiesTests");
        Directory.CreateDirectory(_directory);
        _library = MslLibrary.Load(SyntheticDiaRun.Build(161, _ => false).WriteLibrary(_directory));
    }

    [TearDown]
    public void TearDown()
    {
        _library.Dispose();
        Directory.Delete(_directory, true);
    }

    /// <summary>A match whose fragments elute in the library's proportions, <paramref name="amount"/> strong, its top <paramref name="peakAt"/> scans from the apex.</summary>
    private DiaPrecursorMatch Match(int index, double amount, double apexMinutes = 5, int peakAt = 0)
    {
        var entry = _library.GetEntry(index)!;
        float[] Trace(double height) => Enumerable.Range(-Side, 2 * Side + 1).Select(k => (float)(height * Math.Exp(-(k - peakAt) * (k - peakAt) / 4.0))).ToArray();
        int[] ions = DiaLibrarySearchEngine.QuantityIons(entry, Parameters);
        return new(index, entry.FullSequence, entry.ChargeState, 500, false, new Irt(10), new RtMinutes(apexMinutes), new Irt(10), 1, [1.0], QValue: 0.001)
        {
            Traces = new PrecursorTraces(ions.Select(i => Trace(amount * entry.MatchedFragmentIons[i].Intensity)).ToArray(), Trace(3 * amount), Side, ions.Select(_ => true).ToArray()),
        };
    }

    private List<List<DiaPrecursorMatch>> Quantify(IReadOnlyList<DiaPrecursorMatch>[] runs, IReadOnlyList<DiaPrecursorMatch>[]? reported = null)
    {
        using var quantities = new DiaCrossRunQuantities(_directory, _library, Parameters);
        foreach (var run in runs)
            Assert.That(quantities.AddRun(run, 0.1).Select(m => m.Traces), Is.All.Null, "the traces are on disk, not in memory");
        return quantities.Quantify(reported ?? runs, 2);
    }

    private static double Value(DiaPrecursorMatch match)
    {
        Assert.That(match.Ms2Quantity!.Value.Kind, Is.EqualTo(PrecursorQuantityKind.Value));
        return match.Ms2Quantity.Value.Value;
    }

    /// <summary>The fragments' intensity at the apex and one scan either side, over the most often scored fragments.</summary>
    private static double Sum(DiaPrecursorMatch match) => match.Traces!.Fragments.OrderByDescending(t => t[Side]).Take(CrossRunSignals.FragmentCount).Sum(t => (double)t[Side - 1] + t[Side] + t[Side + 1]);

    /// <summary>
    /// Amounts of 1, 2 and 4 come back so, for each precursor, whichever order its runs list it in, on the scale of its fragments'
    /// summed intensities in its median run. One run alone gives that sum.
    /// </summary>
    [Test]
    public void AmountsKeepTheirRatiosOnTheFragmentsScale()
    {
        DiaPrecursorMatch[][] runs = [[Match(0, 100), Match(1, 7000)], [Match(1, 14000), Match(0, 200)], [Match(0, 400), Match(1, 28000)]];

        var quantified = Quantify(runs);

        for (int index = 0; index < 2; index++)
        {
            double[] values = quantified.Select(run => Value(run.Single(m => m.PrecursorIndex == index))).ToArray();
            Assert.That(values[1], Is.EqualTo(Sum(runs[1].Single(m => m.PrecursorIndex == index))).Within(0.01).Percent);
            Assert.That(values[0], Is.EqualTo(values[1] / 2).Within(0.01).Percent);
            Assert.That(values[2], Is.EqualTo(values[1] * 2).Within(0.01).Percent);
        }
        Assert.That(quantified[1].Select(m => m.PrecursorIndex), Is.EqualTo(new[] { 1, 0 }), "a run's own order is kept");
        Assert.That(Value(Quantify([runs[0]])[0][0]), Is.EqualTo(Sum(runs[0][0])).Within(0.01).Percent);
    }

    /// <summary>
    /// A run whose apex sits on the peak's flank is read at the peak: here two runs have the top at 5 minutes, and the third chose a
    /// scan 3 later (0.1 minutes each).
    /// </summary>
    [Test]
    public void AnApexOnTheFlankIsReadAtThePeak()
    {
        var quantified = Quantify([[Match(0, 100)], [Match(0, 100)], [Match(0, 100, apexMinutes: 5.3, peakAt: -3)]]);

        Assert.That(Value(quantified[2][0]), Is.EqualTo(Value(quantified[0][0])).Within(0.01).Percent);
    }

    /// <summary>A run that found the precursor but does not report it changes nothing in the runs that do.</summary>
    [Test]
    public void OnlyReportedMatchesHaveASay()
    {
        DiaPrecursorMatch[] a = [Match(0, 100)], b = [Match(0, 250)], notReported = [Match(0, 90000), Match(2, 5)];

        var with = Quantify([a, notReported, b], [a, [], b]);

        var without = Quantify([a, b]);
        Assert.That(with[1], Is.Empty);
        Assert.That(new[] { Value(with[0][0]), Value(with[2][0]) }, Is.EqualTo(new[] { Value(without[0][0]), Value(without[1][0]) }).Within(1e-6).Percent);
    }

    /// <summary>
    /// Silence is below the floor, a match with no traces is nothing looked at, and neither is ever 0. The precursor's other runs
    /// are measured all the same. An MS1 signal with no fragment in any run has no scale to be put on, so it is below the floor too.
    /// </summary>
    [Test]
    public void EachKindOfQuantity()
    {
        var ms1Only = Match(1, 100);
        ms1Only = ms1Only with { Traces = ms1Only.Traces! with { Fragments = ms1Only.Traces.Fragments.Select(t => new float[t.Length]).ToArray() } };

        var quantified = Quantify([[Match(0, 100), ms1Only], [Match(0, 0), ms1Only], [Match(0, 100) with { Traces = null }, ms1Only]]);

        Assert.That(quantified.Select(run => run[0].Ms2Quantity!.Value.Kind),
            Is.EqualTo(new[] { PrecursorQuantityKind.Value, PrecursorQuantityKind.BelowFloor, PrecursorQuantityKind.NotLooked }));
        Assert.That(quantified.Select(run => run[1].Ms2Quantity!.Value.Kind), Is.All.EqualTo(PrecursorQuantityKind.BelowFloor));
        Assert.That(quantified.SelectMany(run => run).Skip(1).Select(m => m.Ms2Quantity!.Value.Value), Is.All.NaN, "never 0");
        Assert.That(quantified.SelectMany(run => run).Select(m => m.Ms2Quantity!.Value.Floor), Is.All.EqualTo(DiaLibrarySearchEngine.QuantityFloor));
    }

    /// <summary>
    /// MS1 is believed by its kind. Three of four precursors here have an MS1 signal that is another peptide's (its top elsewhere,
    /// its height at random). The fourth's is far better than its fragments, and brings it close to the truth, the same amount in
    /// every run, all the same. With this many precursors MS1 has a weight, and alone, with no fragment in a run, it is still no value
    /// there, whether or not the precursor has fragments in other runs.
    /// </summary>
    [Test]
    public void AnMs1SignalIsWeighedByWhetherItFollowsTheFragments()
    {
        const int precursors = 320, runs = 6;
        var random = new Random(1);
        float[] Scaled(float[] trace, double log2Error)
        {
            float factor = (float)Math.Pow(2, log2Error * MathNet.Numerics.Distributions.Normal.Sample(random, 0, 1));
            return trace.Select(x => x * factor).ToArray();
        }
        DiaPrecursorMatch Noisy(int index)
        {
            bool follows = index % 4 == 0;
            var match = Match(index, 1000);
            return match with
            {
                Traces = match.Traces! with
                {
                    Fragments = match.Traces.Fragments.Select(t => Scaled(t, 0.4)).ToArray(),
                    Ms1 = follows ? Scaled(match.Traces.Ms1, 0.03) : Scaled(Match(index, 1000, peakAt: 4).Traces!.Ms1, 1.5),
                },
            };
        }
        static DiaPrecursorMatch Ms1Only(DiaPrecursorMatch match) =>
            match with { Traces = match.Traces! with { Fragments = match.Traces.Fragments.Select(t => new float[t.Length]).ToArray() } };

        var quantified = Quantify(Enumerable.Range(0, runs).Select(r => Enumerable.Range(0, precursors).Select(Noisy)
            .Append(Ms1Only(Match(precursors, 1000))).Append(r == 0 ? Ms1Only(Match(precursors + 1, 1000)) : Match(precursors + 1, 1000)).ToList()).ToArray());

        double[] errors = Enumerable.Range(0, precursors / 4).SelectMany(k =>
        {
            double[] logs = quantified.Select(run => Math.Log2(Value(run[4 * k]))).ToArray();
            return logs.Select(x => Math.Abs(x - logs.Average()));
        }).Order().ToArray();
        Assert.That(errors[errors.Length / 2], Is.LessThan(0.04), "log2; 0.07 when every MS1 value is one kind");
        Assert.That(quantified.Select(run => run[precursors].Ms2Quantity!.Value.Kind), Is.All.EqualTo(PrecursorQuantityKind.BelowFloor));
        Assert.That(quantified[0][precursors + 1].Ms2Quantity!.Value.Kind, Is.EqualTo(PrecursorQuantityKind.BelowFloor), "its other runs have fragments");
        Assert.That(quantified[0][precursors + 1].Ms2Quantity!.Value.Value, Is.NaN);
        Assert.That(quantified.Skip(1).Select(run => run[precursors + 1].Ms2Quantity!.Value.Kind), Is.All.EqualTo(PrecursorQuantityKind.Value));
    }

    /// <summary>The traces' file is in the folder while the runs are read, and gone afterwards. Runs added and runs reported must agree.</summary>
    [Test]
    public void TheTemporaryFileIsRemoved()
    {
        string[] before = Directory.GetFiles(_directory);
        using (var quantities = new DiaCrossRunQuantities(_directory, _library, Parameters))
        {
            quantities.AddRun([Match(0, 100)], 0.1);
            Assert.That(Directory.GetFiles(_directory).Except(before).Single(), Does.EndWith(".tmp"));
            Assert.Throws<ArgumentException>(() => quantities.Quantify([], 1));
        }
        Assert.That(Directory.GetFiles(_directory), Is.EquivalentTo(before));
        Assert.That(Quantify([]), Is.Empty, "no run searched");
    }
}
