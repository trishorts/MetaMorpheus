#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using MassSpectrometry;
using MzLibUtil;

namespace EngineLayer.DiaLibrarySearch;

/// <summary>A scan's peaks with their ion mobility: ions of one m/z but different mobility are separate peaks.
/// Isolation windows of one m/z range but different mobility are not told apart.</summary>
/// <param name="OneOverK0">Each peak's inverse reduced mobility, in V·s/cm².</param>
/// <param name="Range">The scan's mobility range: for an MS2 scan, its isolation window's own.</param>
public sealed record MobilityPeaks(MzSpectrum Spectrum, float[] OneOverK0, DoubleRange Range);

/// <summary>
/// Whether a precursor and its fragments share one ion mobility. A trapped ion mobility (TIMS) instrument separates precursors by
/// mobility before it fragments them, so a peptide's fragments carry its mobility, and another ion's signal usually does not.
/// Measured mobilities are compared only with each other: nothing is predicted.
/// </summary>
public static class DiaMobilityAgreement
{
    /// <summary>The columns of <see cref="Measure"/>, in order: the distance in 1/K0 between the fragments' joint peak and the
    /// precursor's, the fragments' mean correlation with their joint trace, the precursor's with it, and the share of the fragments'
    /// signal within <see cref="ShareHalfWidth"/> of the precursor's peak.</summary>
    public static readonly string[] ColumnNames = ["MobilityDifference", "MobilityCoherence", "MobilityMs1Correlation", "MobilityShare"];

    /// <summary>The difference when either peak is missing: wider than any real one, so that missing never reads as agreement.</summary>
    public const double Absent = 0.3;

    /// <summary>In 1/K0: about a peptide peak's width.</summary>
    private const double ShareHalfWidth = 0.015;

    /// <summary>The spacing of a mobility trace's points in 1/K0: about one TIMS scan of a 100 ms ramp.</summary>
    private const double Step = 0.001;

    /// <summary>Empty points before and after a trace: <see cref="FragmentCoElution.SavitzkyGolay9"/> leaves this many unsmoothed at each end.</summary>
    private const int Pad = 4;

    /// <summary>Measures one precursor at its apex, within its isolation window's mobility range. Always finite.</summary>
    /// <param name="ms2">The window's scans round the apex, whose peaks are summed.</param>
    /// <param name="ms1">The MS1 scans round it, likewise.</param>
    public static double[] Measure(IReadOnlyList<double> fragmentMzs, Tolerance fragmentTolerance, IReadOnlyList<MobilityPeaks> ms2,
        IReadOnlyList<double> isotopeMzs, Tolerance ms1Tolerance, IReadOnlyList<MobilityPeaks> ms1)
    {
        double low = ms2.Min(scan => scan.Range.Minimum) - Pad * Step;
        int points = (int)Math.Round((ms2.Max(scan => scan.Range.Maximum) - low) / Step) + 1 + Pad;

        double[] Trace(IReadOnlyList<MobilityPeaks> scans, IEnumerable<double> mzs, Tolerance tolerance)
        {
            var trace = new double[points];
            foreach (double mz in mzs)
                foreach (var scan in scans)
                    foreach (int i in scan.Spectrum.GetPeakIndicesWithinTolerance(mz, tolerance))
                    {
                        int point = (int)Math.Round((scan.OneOverK0[i] - low) / Step);
                        if (point >= Pad && point < points - Pad)
                            trace[point] += scan.Spectrum.YArray[i];
                    }
            return trace;
        }

        var fragments = fragmentMzs.Select(mz => Trace(ms2, [mz], fragmentTolerance)).ToList();
        var smoothed = fragments.Select(FragmentCoElution.SavitzkyGolay9).ToList();
        double[] precursor = FragmentCoElution.SavitzkyGolay9(Trace(ms1, isotopeMzs, ms1Tolerance));
        // Each fragment scaled to its own maximum, so that no single one decides the joint peak
        var joint = new double[points];
        foreach (var trace in smoothed)
        {
            double max = trace.Max();
            for (int p = 0; p < points && max > 0; p++)
                joint[p] += trace[p] / max;
        }

        double coherence = FragmentCoElution.CorrelationsTo(smoothed, joint, 0, points - 1).DefaultIfEmpty(0).Average();
        double jointMax = joint.Max(), precursorMax = precursor.Max();
        if (jointMax <= 0 || precursorMax <= 0)
            return [Absent, coherence, 0, 0];
        int peak = Array.IndexOf(precursor, precursorMax), reach = (int)Math.Round(ShareHalfWidth / Step);
        double near = fragments.Sum(trace => trace.Skip(peak - reach).Take(Math.Min(reach, peak) + reach + 1).Sum());
        return [Math.Abs(Array.IndexOf(joint, jointMax) - peak) * Step, coherence,
            FragmentCoElution.CorrelationsTo([precursor], joint, 0, points - 1)[0], near / fragments.Sum(trace => trace.Sum())];
    }
}
