using EngineLayer;
using EngineLayer.DatabaseLoading;
using EngineLayer.FdrAnalysis;
using EngineLayer.SpectrumMatch;
using MassSpectrometry;
using Nett;
using NUnit.Framework;
using Omics.Fragmentation;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using Readers;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using TaskLayer;

namespace Test
{
    /// <summary>
    /// SearchParameters.PepLimitedModifications: a match carrying a named modification passes the PEP q-value filter only
    /// when its reported PEP is also at or below the limit.
    /// </summary>
    [TestFixture]
    public static class PepLimitForModificationsTests
    {
        private static readonly (string, string) OxidizedMet = ("Common Variable", "Oxidation on M");
        private static readonly (string, string) CarbamidomethylCys = ("Common Fixed", "Carbamidomethyl on C"); // common in the small file searched below
        private const double Threshold = 0.3;

        private static SpectralMatch Match(double? pepLimit, double pep, double? estimatedPep, bool pepTrained = true)
        {
            var peptide = new Protein("PEPTIDEK", "target").Digest(new DigestionParams(minPeptideLength: 1), new List<Modification>(), new List<Modification>()).First();
            var dataScan = new MsDataScan(new MzSpectrum(new double[] { 1 }, new double[] { 1 }, false), 0, 1, true, Polarity.Positive, double.NaN,
                null, null, MZAnalyzerType.Orbitrap, double.NaN, null, null, "scan=1", double.NaN, null, null, double.NaN, null, DissociationType.HCD, 0, null);
            var psm = new PeptideSpectralMatch(peptide, 0, 10, 0, new Ms2ScanWithSpecificMass(dataScan, 2, 0, "File", new CommonParameters()),
                new CommonParameters(), new List<MatchedFragmentIon>());
            psm.ResolveAllAmbiguities();
            psm.PsmFdrInfo = new FdrInfo { QValue = 0.001, QValueNotch = 0.001, PEP_QValue = 0.001, PEP = pep, EstimatedPep = estimatedPep, PepTrained = pepTrained, PepLimit = pepLimit };
            return psm;
        }

        [TestCase(null, 0.9, 0.9, true, true, TestName = "PepLimit_NotSet_KeepsTheMatch")]
        [TestCase(0.05, 0.9, 0.05, true, true, TestName = "PepLimit_AtTheLimit_KeepsTheMatch_ByTheReportedPepNotTheRawOne")]
        [TestCase(0.05, 0.001, 0.051, true, false, TestName = "PepLimit_AboveTheLimit_DropsTheMatch_ByTheReportedPepNotTheRawOne")]
        [TestCase(0.05, 0.051, null, true, false, TestName = "PepLimit_NoEstimatedPep_ReadsTheRawOne")]
        [TestCase(0.05, 0.9, 0.9, false, true, TestName = "PepLimit_PepNotTrained_KeepsTheMatch")]
        public static void ThePepQValueFilterHoldsAMatchToItsLimit(double? limit, double pep, double? estimatedPep, bool trained, bool passes)
        {
            var filtered = FilteredPsms.Filter(new[] { Match(limit, pep, estimatedPep, trained) }, new CommonParameters());

            Assert.That((filtered.FilteredPsmsList.Count, filtered.LeftOutByPepLimit), Is.EqualTo(passes ? (1, 0) : (0, 1)));
        }

        [TestCase(FilterType.QValue)]
        [TestCase(FilterType.QValueNotch)]
        public static void OtherFiltersIgnoreTheLimit(FilterType filter)
        {
            var filtered = FilteredPsms.Filter(new[] { Match(0.05, 0.9, 0.9) }, new CommonParameters(identificationFilter: filter));

            Assert.That((filtered.FilteredPsmsList.Count, filtered.LeftOutByPepLimit), Is.EqualTo((1, 0)));
        }

        [Test]
        public static void NothingIsLimitedByDefault_AndATaskFileKeepsTheLimit()
        {
            Assert.That(new SearchParameters().PepLimitedModifications, Is.Empty);

            var task = new SearchTask();
            task.SearchParameters.PepLimitedModifications = new() { OxidizedMet, ("UniProt", "Phosphoserine on S") };
            task.SearchParameters.ModificationPepLimit = 0.02;
            var read = Toml.ReadString<SearchTask>(Toml.WriteString(task, MetaMorpheusTask.tomlConfig), MetaMorpheusTask.tomlConfig).SearchParameters;

            Assert.That(read.PepLimitedModifications, Is.EqualTo(task.SearchParameters.PepLimitedModifications));
            Assert.That(read.ModificationPepLimit, Is.EqualTo(0.02));
        }

        [Test]
        public static void ALimitThatChangesNothing_IsReported()
        {
            var search = new SearchParameters();
            Assert.That(SearchTask.PepLimitWarnings(search, new CommonParameters(identificationFilter: FilterType.QValue)), Is.Empty, "no limit, nothing to report");

            search.PepLimitedModifications = new() { OxidizedMet };
            Assert.That(SearchTask.PepLimitWarnings(search, new CommonParameters()), Is.Empty);
            Assert.That(SearchTask.PepLimitWarnings(search, new CommonParameters(identificationFilter: FilterType.QValue)).Single(), Does.Contain("does not filter by the PEP q-value"));

            search.PepLimitedModifications.Add(("Common Variable", "Oxydation on M"));
            Assert.That(SearchTask.PepLimitWarnings(search, new CommonParameters()).Single(), Does.Contain("Oxydation on M (Common Variable)"));

            search.PepLimitedModifications = new() { OxidizedMet };
            search.SearchType = SearchType.NonSpecific;
            Assert.That(SearchTask.PepLimitWarnings(search, new CommonParameters()).Single(), Does.Contain("non-specific"));
        }

        /// <summary>
        /// A whole search with and without the limit. The limited search must lose exactly the matches the unlimited one
        /// reports with the modification and a PEP above the limit. No other row changes here, because no protein in this small
        /// file depends on a match the limit leaves out.
        /// </summary>
        [Test]
        public static void ASearchLosesExactlyTheLimitedMatchesAboveTheLimit()
        {
            var (unlimited, unlimitedPeptides, _) = Search("PepLimit_off", null);
            static bool Limited(PsmFromTsv p) => p.FullSequence.Contains("[" + CarbamidomethylCys.Item1 + ":" + CarbamidomethylCys.Item2 + "]");
            var pepsOfPassing = unlimitedPeptides.Where(p => Limited(p) && p.PEP_QValue <= Threshold).Select(p => p.PEP).OrderBy(p => p).ToList();
            Assert.That(pepsOfPassing.Distinct().Count(), Is.GreaterThan(1), "the fixture needs carbamidomethyl matches on both sides of a limit");
            double limit = pepsOfPassing.First(p => p > pepsOfPassing[0]) - 1e-12;

            var (limited, limitedPeptides, results) = Search("PepLimit_on", limit);

            static string Key(PsmFromTsv p) => $"{p.FileNameWithoutExtension} {p.Ms2ScanNumber} {p.FullSequence} {p.PEP} {p.PEP_QValue}";
            bool Lost(PsmFromTsv p) => p.PEP_QValue <= Threshold && Limited(p) && p.PEP > limit;
            var lost = unlimited.Where(Lost).ToList();
            TestContext.Out.WriteLine($"{unlimited.Count} matches, {unlimitedPeptides.Count} peptides, {string.Join(" ", pepsOfPassing)} limited, {lost.Count} lost at {limit}");
            Assert.That(limited.Select(Key), Is.EquivalentTo(unlimited.Except(lost).Select(Key)));
            Assert.That(unlimitedPeptides.Any(Lost), "the peptide table must have one to lose");
            Assert.That(limitedPeptides.Select(Key), Is.EquivalentTo(unlimitedPeptides.Where(p => !Lost(p)).Select(Key)));
            Assert.That(results, Has.Some.Contains($"on named modifications left out {lost.Count(p => p.DecoyContamTarget == "T")} more."));
        }

        private static (List<PsmFromTsv> Psms, List<PsmFromTsv> Peptides, string[] Results) Search(string name, double? limit)
        {
            string data = Path.Combine(TestContext.CurrentContext.TestDirectory, "TestData");
            string folder = Path.Combine(TestContext.CurrentContext.TestDirectory, name);
            if (Directory.Exists(folder)) Directory.Delete(folder, true);

            var task = new SearchTask { CommonParameters = new CommonParameters(qValueCutoffForPepCalculation: 0.1, filterThreshold: Threshold) };
            task.SearchParameters.DoLabelFreeQuantification = false;
            task.SearchParameters.WriteHighQValuePsms = false;
            if (limit.HasValue)
            {
                task.SearchParameters.PepLimitedModifications = new() { CarbamidomethylCys };
                task.SearchParameters.ModificationPepLimit = limit.Value;
            }

            // QvalueThresholdOverride is process-wide: it lets this small file train PEP.
            var qValueOverride = typeof(FdrAnalysisEngine).GetProperty("QvalueThresholdOverride")!;
            lock (EverythingRunnerEngineTestCase.myLock)
            {
                try
                {
                    qValueOverride.SetValue(null, true);
                    new EverythingRunnerEngine(new List<(string, MetaMorpheusTask)> { ("search", task) },
                        new List<string> { Path.Combine(data, "TaGe_SA_HeLa_04_subset_longestSeq.mzML") },
                        new List<DbForTask> { new(Path.Combine(data, "hela_snip_for_unitTest.fasta"), false) }, folder).Run();
                }
                finally
                {
                    qValueOverride.SetValue(null, false);
                }
            }

            var psms = SpectrumMatchTsvReader.ReadPsmTsv(Path.Combine(folder, "search", "AllPSMs.psmtsv"), out _);
            var peptides = SpectrumMatchTsvReader.ReadPsmTsv(Path.Combine(folder, "search", "AllPeptides.psmtsv"), out _);
            string[] results = File.ReadAllLines(Path.Combine(folder, "search", "results.txt"));
            Directory.Delete(folder, true);
            return (psms, peptides, results);
        }
    }
}
