#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading.Tasks;

namespace EngineLayer.DiaLibrarySearch;

/// <summary>
/// One scan's peaks with their ion mobility: ions of one m/z but different mobility are separate peaks. The three lists run
/// together, in ascending m/z.
/// </summary>
/// <param name="OneOverK0">Each peak's inverse reduced mobility, in V·s/cm².</param>
/// <param name="LowestOneOverK0">Where the scan's mobility range begins: for an MS2 scan, its isolation window's own range.</param>
/// <param name="HighestOneOverK0">Where it ends.</param>
public sealed record MobilityPeaks(double[] Mzs, double[] Intensities, float[] OneOverK0, double LowestOneOverK0, double HighestOneOverK0);

/// <summary>
/// Whether a precursor and its fragments share one ion mobility. A trapped ion mobility (TIMS) instrument separates precursors by
/// mobility before it fragments them, so a peptide's fragments carry its mobility, and signal of another ion usually does not.
/// </summary>
/// <remarks>
/// Only measured mobilities are compared with each other: nothing is predicted, and nothing depends on a row being a target or a
/// decoy. On two diaPASEF runs (PXD017703), decoys and entrapment targets had the same values, at every charge.
/// </remarks>
public static class DiaMobilityAgreement
{
    /// <summary>The columns of <see cref="Measure"/>, in order.</summary>
    public static readonly string[] ColumnNames =
    [
        "MobilityDifference",      // |fragments' joint peak - precursor's MS1 peak|, in 1/K0
        "MobilityCoherence",       // mean correlation of each fragment's mobility trace with the joint trace
        "MobilityMs1Correlation",  // the joint trace's correlation with the precursor's
        "MobilityShareNarrow",     // share of the fragments' signal within 0.015 of the precursor's 1/K0
        "MobilityShareWide",       // and within 0.03
        "MobilityFragmentWidth",   // width at half height of the joint peak
        "MobilityMs1Width",        // and of the precursor's
    ];

    /// <summary>The most intense library fragments that are read.</summary>
    public const int FragmentCount = 6;

    /// <summary>The precursor's isotope peaks that are read, from the monoisotopic.</summary>
    public const int IsotopeCount = 3;

    /// <summary>What a difference or a width reads when there is no signal to measure it on: wider than any real one, so missing never looks like agreement.</summary>
    public const double Absent = 0.3;

    private const double NarrowHalfWidth = 0.015, WideHalfWidth = 0.03;

    /// <summary>The spacing of a mobility trace's points in 1/K0: about one TIMS scan of a 100 ms ramp.</summary>
    private const double Step = 0.001;

    /// <summary>The Gaussian that smooths a trace: its standard deviation is 3 points, and past 9 it adds nothing. A peptide's peak is about 13 points wide at half height.</summary>
    private static readonly double[] SmoothingWeights = Enumerable.Range(0, 10).Select(d => Math.Exp(-0.5 * d * d / 9.0)).ToArray();

    /// <summary>
    /// Measures one precursor at its apex, inside the isolation window's own mobility range. Always finite.
    /// </summary>
    /// <param name="fragmentMzs">Its most intense library fragments.</param>
    /// <param name="ms2">The window's scans at the apex and either side, whose peaks are summed.</param>
    /// <param name="precursorMzs">Its isotope peaks.</param>
    /// <param name="ms1">The MS1 scans nearest the apex, likewise.</param>
    /// <returns>The columns named by <see cref="ColumnNames"/>.</returns>
    public static double[] Measure(IReadOnlyList<double> fragmentMzs, double fragmentPpm, IReadOnlyList<MobilityPeaks> ms2,
        IReadOnlyList<double> precursorMzs, double ms1Ppm, IReadOnlyList<MobilityPeaks> ms1)
    {
        double[] nothing = [Absent, 0, 0, 0, 0, Absent, Absent];
        if (ms2.Count == 0)
            return nothing;
        double low = ms2.Min(s => s.LowestOneOverK0), high = ms2.Max(s => s.HighestOneOverK0);
        int points = (int)Math.Round((high - low) / Step) + 1;

        // Each fragment scaled to its own maximum, so that no single one decides the joint peak
        var fragments = fragmentMzs.Select(mz => Trace(ms2, [mz], fragmentPpm, low, points)).ToArray();
        var smoothed = fragments.Where(t => t.Any(v => v > 0)).Select(Smoothed).ToList();
        var joint = new double[points];
        foreach (var trace in smoothed)
        {
            double max = trace.Max();
            for (int i = 0; i < points; i++)
                joint[i] += trace[i] / max;
        }
        double[] precursor = Smoothed(Trace(ms1, precursorMzs, ms1Ppm, low, points));
        int jointApex = ApexOf(joint), precursorApex = ApexOf(precursor);
        bool seen = smoothed.Count > 0, precursorSeen = precursor[precursorApex] > 0;

        double[] columns = nothing;
        if (seen)
        {
            columns[1] = smoothed.Sum(trace => Correlation(trace, joint)) / fragments.Length;
            columns[5] = WidthAtHalfHeight(joint, jointApex);
        }
        if (precursorSeen)
            columns[6] = WidthAtHalfHeight(precursor, precursorApex);
        if (seen && precursorSeen)
        {
            columns[0] = Math.Min(Absent, Math.Abs(jointApex - precursorApex) * Step);
            columns[2] = Correlation(joint, precursor);
            columns[3] = Share(fragments, precursorApex, NarrowHalfWidth);
            columns[4] = Share(fragments, precursorApex, WideHalfWidth);
        }
        return columns;
    }

    /// <summary>
    /// Measures each row in <paramref name="measured"/> and appends its columns, or appends none when no scan of the run has
    /// mobility, so that a run without it is scored exactly as before.
    /// </summary>
    /// <param name="columnsOf">A match's columns; null when its scans have no mobility.</param>
    /// <returns>What it did, for the log.</returns>
    internal static string Append(IReadOnlyList<DiaPrecursorMatch> matches, double[]?[] columns, int[] measured, Func<DiaPrecursorMatch, double[]?> columnsOf, int threads)
    {
        var read = new double[]?[measured.Length];
        // In scan order, so that a reader that fetches scans as they are asked for is asked for neighbouring ones together
        int[] order = Enumerable.Range(0, measured.Length).OrderBy(k => matches[measured[k]].ApexScanNumber).ToArray();
        Parallel.For(0, order.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, threads) },
            k => read[order[k]] = columnsOf(matches[measured[order[k]]]));
        int found = read.Count(r => r is not null);
        if (found == 0)
            return "mobility agreement left out: no scan has mobility";
        double[] absent = Measure([], 0, [], [], 0, []);
        for (int k = 0; k < measured.Length; k++)
            columns[measured[k]] = [.. columns[measured[k]]!, .. read[k] ?? absent];
        return $"mobility agreement: {found} of {measured.Length} precursors measured";
    }

    /// <summary>The summed intensity of every peak within tolerance of any of the ions, along 1/K0 from <paramref name="low"/>.</summary>
    private static double[] Trace(IReadOnlyList<MobilityPeaks> scans, IReadOnlyList<double> mzs, double ppm, double low, int points)
    {
        var trace = new double[points];
        foreach (var scan in scans)
            foreach (double mz in mzs)
            {
                double last = mz * (1 + ppm * 1e-6);
                int i = Array.BinarySearch(scan.Mzs, mz * (1 - ppm * 1e-6));
                if (i < 0)
                    i = ~i;
                for (; i < scan.Mzs.Length && scan.Mzs[i] <= last; i++)
                {
                    int at = (int)Math.Round((scan.OneOverK0[i] - low) / Step);
                    if (at >= 0 && at < points)
                        trace[at] += scan.Intensities[i];
                }
            }
        return trace;
    }

    private static double[] Smoothed(double[] trace)
    {
        var smooth = new double[trace.Length];
        int reach = SmoothingWeights.Length - 1;
        for (int i = 0; i < trace.Length; i++)
            if (trace[i] > 0)
                for (int j = Math.Max(0, i - reach); j <= Math.Min(trace.Length - 1, i + reach); j++)
                    smooth[j] += trace[i] * SmoothingWeights[Math.Abs(i - j)];
        return smooth;
    }

    /// <summary>The share of the traces' signal within <paramref name="halfWidth"/> of a point.</summary>
    private static double Share(double[][] traces, int centre, double halfWidth)
    {
        int reach = (int)Math.Round(halfWidth / Step);
        double inside = 0, total = 0;
        foreach (var trace in traces)
            for (int i = 0; i < trace.Length; i++)
            {
                total += trace[i];
                if (Math.Abs(i - centre) <= reach)
                    inside += trace[i];
            }
        return total > 0 ? inside / total : 0;
    }

    private static double WidthAtHalfHeight(double[] trace, int apex)
    {
        int first = apex, last = apex;
        while (first > 0 && trace[first - 1] >= trace[apex] / 2)
            first--;
        while (last < trace.Length - 1 && trace[last + 1] >= trace[apex] / 2)
            last++;
        return Math.Min(Absent, (last - first) * Step);
    }

    private static int ApexOf(double[] trace)
    {
        int apex = 0;
        for (int i = 1; i < trace.Length; i++)
            if (trace[i] > trace[apex])
                apex = i;
        return apex;
    }

    private static double Correlation(double[] a, double[] b)
    {
        double r = MathNet.Numerics.Statistics.Correlation.Pearson(a, b);
        return double.IsFinite(r) ? r : 0;
    }
}
