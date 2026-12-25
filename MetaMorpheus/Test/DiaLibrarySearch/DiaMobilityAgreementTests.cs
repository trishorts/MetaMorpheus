#nullable enable
using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using Chromatography.RetentionTimeCalibration;
using EngineLayer;
using EngineLayer.DiaLibrarySearch;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using Readers.SpectralLibrary;

namespace Test.DiaLibrarySearch;

/// <summary>
/// Whether a precursor and its fragments share one ion mobility: the columns on peaks whose mobility is known, and the
/// promise that a run without mobility is scored exactly as before.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class DiaMobilityAgreementTests
{
    private const double Low = 0.8, High = 1.1, Ppm = 15;
    private static readonly double[] Fragments = [300, 400, 500, 600];
    private static readonly double[] Precursor = [700, 700.5, 701];

    private static MobilityPeaks Scan(params (double Mz, double Intensity, double OneOverK0)[] peaks)
    {
        var sorted = peaks.OrderBy(p => p.Mz).ToArray();
        return new MobilityPeaks(sorted.Select(p => p.Mz).ToArray(), sorted.Select(p => p.Intensity).ToArray(), sorted.Select(p => (float)p.OneOverK0).ToArray(), Low, High);
    }

    private static MobilityPeaks FragmentsAt(double oneOverK0, params (double, double, double)[] others) =>
        Scan([.. Fragments.Select(mz => (mz, 1000.0, oneOverK0)), .. others]);

    private static MobilityPeaks PrecursorAt(double oneOverK0) => Scan([.. Precursor.Select(mz => (mz, 1000.0, oneOverK0))]);

    private static Dictionary<string, double> Measure(MobilityPeaks[] ms2, MobilityPeaks[] ms1)
    {
        double[] values = DiaMobilityAgreement.Measure(Fragments, Ppm, ms2, Precursor, Ppm, ms1);
        Assert.That(values, Has.Length.EqualTo(DiaMobilityAgreement.ColumnNames.Length));
        Assert.That(values, Has.All.Matches<double>(double.IsFinite));
        return DiaMobilityAgreement.ColumnNames.Zip(values).ToDictionary(p => p.First, p => p.Second);
    }

    [Test]
    public void AtOneMobilityEverythingAgrees()
    {
        var c = Measure([FragmentsAt(0.95)], [PrecursorAt(0.95)]);

        Assert.That(c["MobilityDifference"], Is.Zero);
        Assert.That(c["MobilityCoherence"], Is.EqualTo(1).Within(1e-9));
        Assert.That(c["MobilityMs1Correlation"], Is.EqualTo(1).Within(1e-9));
        Assert.That(c["MobilityShareNarrow"], Is.EqualTo(1));
        Assert.That(c["MobilityFragmentWidth"], Is.EqualTo(c["MobilityMs1Width"]).And.LessThan(0.01));
    }

    /// <summary>The precursor of another ion, 0.05 away: the fragments still agree with one another, and not with it.</summary>
    [Test]
    public void APrecursorAtAnotherMobilityDisagrees()
    {
        var c = Measure([FragmentsAt(0.95)], [PrecursorAt(0.90)]);

        Assert.That(c["MobilityDifference"], Is.EqualTo(0.05).Within(1e-9));
        Assert.That(c["MobilityCoherence"], Is.EqualTo(1).Within(1e-9));
        Assert.That(c["MobilityMs1Correlation"], Is.LessThan(0.1));
        Assert.That(c["MobilityShareWide"], Is.Zero);
    }

    /// <summary>One fragment's m/z also holds a stronger ion of another mobility. The joint peak stays with the other three.</summary>
    [Test]
    public void AnInterferingIonLowersTheAgreementAndDoesNotMoveThePeak()
    {
        var clean = Measure([FragmentsAt(0.95)], [PrecursorAt(0.95)]);
        var interfered = Measure([FragmentsAt(0.95, (400.001, 5000, 0.86))], [PrecursorAt(0.95)]);

        Assert.That(interfered["MobilityDifference"], Is.Zero);
        Assert.That(interfered["MobilityCoherence"], Is.LessThan(clean["MobilityCoherence"] - 0.1));
        Assert.That(interfered["MobilityShareNarrow"], Is.EqualTo(4000.0 / 9000).Within(1e-9));
    }

    /// <summary>Peaks of one ion split in mobility, or spread over the three scans, are summed; a peak out of m/z tolerance is not read.</summary>
    [Test]
    public void ScansAreSummedAndOtherIonsAreNotRead()
    {
        var once = Measure([FragmentsAt(0.95)], [PrecursorAt(0.95)]);
        var thrice = Measure([FragmentsAt(0.95), FragmentsAt(0.95), FragmentsAt(0.95, (400.1, 1e6, 0.85))], [PrecursorAt(0.95), PrecursorAt(0.95)]);

        foreach (var (name, value) in once)
            Assert.That(thrice[name], Is.EqualTo(value).Within(1e-9), name);
    }

    /// <summary>What is missing reads as the absent value, never as a difference of 0.</summary>
    [Test]
    public void MissingSignalNeverLooksLikeAgreement()
    {
        var elsewhere = Scan((900, 1000, 0.95));
        foreach (var c in new[] { Measure([FragmentsAt(0.95)], []), Measure([FragmentsAt(0.95)], [elsewhere]), Measure([elsewhere], [PrecursorAt(0.95)]), Measure([], [PrecursorAt(0.95)]) })
        {
            Assert.That(c["MobilityDifference"], Is.EqualTo(DiaMobilityAgreement.Absent));
            Assert.That(c["MobilityMs1Correlation"], Is.Zero);
            Assert.That(c["MobilityShareWide"], Is.Zero);
        }
        Assert.That(Measure([FragmentsAt(0.95)], [])["MobilityCoherence"], Is.EqualTo(1).Within(1e-9), "the fragments can agree with one another without MS1");
    }

    /// <summary>The precursor lies outside the window's mobility range, or on its very edge.</summary>
    [Test]
    public void TheEdgeOfTheWindowIsHandled()
    {
        var outside = Measure([FragmentsAt(High)], [PrecursorAt(High + 0.02)]);
        Assert.That(outside["MobilityDifference"], Is.EqualTo(DiaMobilityAgreement.Absent), "MS1 is read only inside the window's range");
        foreach (double edge in new[] { Low, High })
            Assert.That(Measure([FragmentsAt(edge)], [PrecursorAt(edge)])["MobilityDifference"], Is.Zero);
    }

    /// <summary>
    /// The band of 300 weak targets and 100 decoys that nothing else tells apart. A quarter of the decoys agree in
    /// mobility, as the targets do; the others fall.
    /// </summary>
    [Test]
    public void TheTreesReadTheColumns()
    {
        var (matches, apply) = Band();
        double[] agree = DiaMobilityAgreement.Measure(Fragments, Ppm, [FragmentsAt(0.95)], Precursor, Ppm, [PrecursorAt(0.95)]);
        double[] disagree = DiaMobilityAgreement.Measure(Fragments, Ppm, [FragmentsAt(0.95)], Precursor, Ppm, [PrecursorAt(0.85)]);
        bool Disagrees(DiaPrecursorMatch m) => m.IsDecoy && m.PrecursorIndex % 16 != 0;
        int InTheBandsTop(List<DiaPrecursorMatch> applied) =>
            applied.Where(m => m.PrecursorIndex >= 1000).OrderByDescending(m => m.Score).Take(300).Count(Disagrees);

        var lines = new List<string>();
        var without = apply(null, null);
        var with = apply(m => Disagrees(m) ? disagree : agree, lines.Add);

        Assert.That(InTheBandsTop(without), Is.GreaterThan(25));
        Assert.That(InTheBandsTop(with), Is.LessThan(5));
        Assert.That(lines, Has.One.EqualTo("mobility agreement: 1400 of 1400 precursors measured"));
        Assert.That(with.Select(m => m.Score).Order(), Is.EqualTo(matches.Select(m => m.Score).Order()), "the values stay the classifier's own");
        Assert.That(apply(m => Disagrees(m) ? disagree : agree, null).Select(m => m.Score), Is.EqualTo(with.Select(m => m.Score)), "the report only says what was done");
    }

    /// <summary>A file in which no scan has mobility gets no such columns: every score is the same to the last digit.</summary>
    [Test]
    public void WithoutMobilityTheScoresAreIdentical()
    {
        var (_, apply) = Band();
        var lines = new List<string>();

        Assert.That(apply(_ => null, lines.Add).Select(m => m.Score), Is.EqualTo(apply(null, null).Select(m => m.Score)));
        Assert.That(lines, Has.One.StartsWith("mobility agreement left out"));
    }

    private static (List<DiaPrecursorMatch> Matches, Func<Func<DiaPrecursorMatch, double[]?>?, Action<string>?, List<DiaPrecursorMatch>> Apply) Band()
    {
        var random = new Random(7);
        DiaPrecursorMatch Match(int i, double score, bool decoy) =>
            new(i, $"PEPTIDE{i}K", 2, 500, decoy, new Irt(0), new RtMinutes(1 + i % 19), new Irt(0), score, [score]);
        var matches = Enumerable.Range(0, 1000).Select(i => Match(i, 10 + random.NextDouble(), false)).ToList();
        matches.AddRange(Enumerable.Range(1000, 400).Select(i => Match(i, 5 + random.NextDouble(), i % 4 == 0)));
        var scans = Enumerable.Range(0, 21).Select(s => SyntheticDiaRun.Scan(new MzSpectrum([300.0, 400, 500, 600], [1000.0, 800, 600, 400], false), s + 1, s, 500)).ToArray();
        DiaNeighbourEvidence.PrecursorIons Of(int index) => new([(300, 1), (400, 0.8), (500, 0.6), (600, 0.4)], [300, 400, 500, 600], $"BASE{index}");
        return (matches, (mobilityOf, report) => DiaNeighbourEvidence.Apply(matches, Of, [(490, 510)], [scans], 2, 20, 3, true, 12, 0, report: report, mobilityOf: mobilityOf));
    }

    /// <summary>
    /// The engine asks for the scans round each apex, MS1 and MS2, and gives one answer on any number of threads. With a
    /// source that has no mobility, every match is identical to a search without one.
    /// </summary>
    [Test]
    public void TheEngineReadsMobilityRoundTheApexOnAnyNumberOfThreads()
    {
        var run = SyntheticDiaRun.Build(200, entry => !entry.IsDecoy && SyntheticDiaRun.Bucket(entry, 4) != 0, withMs1: true);
        string directory = Path.Combine(TestContext.CurrentContext.TestDirectory, "DiaMobilityAgreementTests");
        Directory.CreateDirectory(directory);
        try
        {
            using var library = MslLibrary.Load(run.WriteLibrary(directory));
            var map = IrtCalibration.Line((new RtMinutes(SyntheticDiaRun.TrueRtMinutes(-20)), new Irt(-20)), (new RtMinutes(SyntheticDiaRun.TrueRtMinutes(120)), new Irt(120)));
            var orders = run.Scans.ToDictionary(s => s.OneBasedScanNumber);
            var asked = new ConcurrentDictionary<int, bool>();
            MobilityPeaks Peaks(int number)
            {
                asked[number] = true;
                var spectrum = orders[number].MassSpectrum;
                return new MobilityPeaks(spectrum.XArray, spectrum.YArray, spectrum.XArray.Select(mz => (float)(0.8 + mz % 0.3)).ToArray(), 0.8, 1.1);
            }
            List<(int, double, double)> Search(Func<int, MobilityPeaks?>? peaks, int threads) => ((DiaLibrarySearchResults)new DiaLibrarySearchEngine(run.Scans, library, map,
                    new DiaLibrarySearchParameters { MobilityPeaks = peaks }, new CommonParameters(maxThreadsToUsePerFile: threads), [], []).Run())
                .Matches.Select(m => (m.PrecursorIndex, m.Score, m.QValue)).ToList();

            var one = Search(Peaks, 1);
            Assert.That(asked.Keys.Select(n => orders[n].MsnOrder).Distinct(), Is.EquivalentTo(new[] { 1, 2 }));
            Assert.That(Search(Peaks, 4), Is.EqualTo(one));
            Assert.That(Search(_ => null, 4), Is.EqualTo(Search(null, 4)));
            Assert.That(new DiaLibrarySearchParameters().MobilityPeaks, Is.Null, "off by default");
        }
        finally
        {
            Directory.Delete(directory, true);
        }
    }
}
