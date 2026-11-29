#nullable enable
using EngineLayer.DiaLibrarySearch;

namespace TaskLayer;

/// <summary>
/// The settings a user sets for a DIA library search, as TOML. Only what a user should touch is here; the engine's
/// <see cref="DiaLibrarySearchParameters"/> (a positional record holding a run's calibration, which TOML cannot carry) is
/// built from these at run time, everything else at the engine's benchmarked defaults.
/// </summary>
public class DiaLibrarySearchTaskParameters
{
    /// <summary>
    /// Fragment m/z tolerance, ppm. 20 by default, for Orbitrap MS2; set 10 for Orbitrap Astral MS2, which gained 2.5-13% on
    /// PXD071205's 5-min runs (see <see cref="DiaLibrarySearchParameters.FragmentTolerancePpm"/>).
    /// </summary>
    public double FragmentTolerancePpm { get; set; } = new DiaLibrarySearchParameters().FragmentTolerancePpm;

    /// <summary>MS1 precursor m/z tolerance, ppm, around the run's calibrated MS1 offset.</summary>
    public double Ms1TolerancePpm { get; set; } = new DiaLibrarySearchParameters().Ms1TolerancePpm;

    /// <summary>Seed for the classifier, so a search can be repeated exactly.</summary>
    public int ClassifierSeed { get; set; } = new DiaLibrarySearchParameters().ClassifierSeed;

    /// <summary>
    /// BENCH BRANCH ONLY (the Q1 HYE benchmark's variants; never in a PR): how many fragments a quantity sums, chosen across
    /// runs (<see cref="DiaLibrarySearchParameters.QuantityFragmentCount"/>); 0 sums every scored fragment.
    /// </summary>
    public int QuantityFragmentCount { get; set; }

    /// <summary>BENCH BRANCH ONLY: <see cref="DiaLibrarySearchParameters.QuantityCorrelationGate"/>.</summary>
    public double QuantityCorrelationGate { get; set; }

    /// <summary>BENCH BRANCH ONLY: <see cref="DiaLibrarySearchParameters.QuantityInterferenceCorrection"/>.</summary>
    public bool QuantityInterferenceCorrection { get; set; }

    /// <summary>The engine's parameters for these settings, before a run's calibration is applied.</summary>
    public DiaLibrarySearchParameters ToEngineParameters() => new()
    {
        FragmentTolerancePpm = FragmentTolerancePpm,
        Ms1TolerancePpm = Ms1TolerancePpm,
        ClassifierSeed = ClassifierSeed,
        QuantityFragmentCount = QuantityFragmentCount > 0 ? QuantityFragmentCount : null,
        QuantityCorrelationGate = QuantityCorrelationGate,
        QuantityInterferenceCorrection = QuantityInterferenceCorrection,
    };
}
