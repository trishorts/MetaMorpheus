#nullable enable
using EngineLayer.DiaLibrarySearch;
using MassSpectrometry;
using MathNet.Numerics.Statistics;
using Microsoft.Win32.SafeHandles;
using Readers.SpectralLibrary;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Runtime.InteropServices;
using System.Threading.Tasks;

namespace TaskLayer;

/// <summary>
/// Each reported precursor's quantity in each run, estimated from its traces in all runs together: mzLib's
/// <see cref="CrossRunSignals"/> chooses where on the peak and from which fragments it is read, and <see cref="CrossRunQuantity"/>
/// weighs its MS1 signal and fragments. A run's traces wait in a temporary file until every run is in (about 1.7 KB a precursor, so
/// 200 runs of 100,000 are 34 GB), and are read back one precursor at a time.
/// </summary>
internal sealed class DiaCrossRunQuantities : IDisposable
{
    private readonly MslLibrary _library;
    private readonly DiaLibrarySearchParameters _parameters;
    private readonly FileStream _file;
    private readonly List<(Dictionary<int, long> At, double MinutesPerScan)> _runs = [];

    /// <param name="folder">Where the temporary file goes; it deletes itself when this is disposed, or the program ends.</param>
    /// <param name="library">The library searched. It is not disposed here.</param>
    public DiaCrossRunQuantities(string folder, MslLibrary library, DiaLibrarySearchParameters parameters)
    {
        _library = library;
        _parameters = parameters;
        _file = new FileStream(Path.Combine(folder, $"DiaTraces_{Guid.NewGuid():N}.tmp"), FileMode.CreateNew, FileAccess.ReadWrite, FileShare.None, 1 << 20, FileOptions.DeleteOnClose);
    }

    /// <summary>Takes the next run's traces, and gives its matches back without them.</summary>
    public List<DiaPrecursorMatch> AddRun(IReadOnlyList<DiaPrecursorMatch> matches, double minutesPerScan)
    {
        var at = new Dictionary<int, long>();
        // In the order they are read back in, so each run is read from front to back
        foreach (var match in matches.Where(m => m.Traces is not null).OrderBy(m => m.PrecursorIndex))
        {
            at[match.PrecursorIndex] = _file.Position;
            foreach (float[] trace in match.Traces!.Fragments)
                _file.Write(MemoryMarshal.AsBytes<float>(trace));
            _file.Write(MemoryMarshal.AsBytes<float>(match.Traces.Ms1));
            _file.Write(MemoryMarshal.AsBytes<bool>(match.Traces.Scored));
        }
        _runs.Add((at, minutesPerScan));
        return matches.Select(m => m with { Traces = null }).ToList();
    }

    /// <summary>
    /// The matches with their quantity (<see cref="DiaPrecursorMatch.Ms2Quantity"/>): below the floor in a run where no fragment kept
    /// gave a signal, whatever its MS1 shows, and nothing looked at when the engine read no traces.
    /// </summary>
    /// <param name="reported">Each run's reported matches, the runs in the order they were added. No other precursor or run has a say.</param>
    public List<List<DiaPrecursorMatch>> Quantify(IReadOnlyList<IReadOnlyList<DiaPrecursorMatch>> reported, int maxThreads)
    {
        int runs = _runs.Count;
        if (reported.Count != runs)
            throw new ArgumentException($"Matches are given for {reported.Count} runs, and {runs} were added.", nameof(reported));
        if (runs == 0)
            return []; // stopped before a run was searched
        int[] precursors = reported.SelectMany(run => run).Select(m => m.PrecursorIndex).Distinct().Order().ToArray();
        var row = precursors.Select((index, p) => (index, p)).ToDictionary(x => x.index, x => x.p);
        double[] apex = Enumerable.Repeat(double.NaN, precursors.Length * runs).ToArray();
        for (int r = 0; r < runs; r++)
            foreach (var match in reported[r].Where(m => _runs[r].At.ContainsKey(m.PrecursorIndex)))
                apex[row[match.PrecursorIndex] * runs + r] = match.ApexRt.Value;

        double[] times = CrossRunSignals.WithoutDrift(apex, runs, maxThreads);
        double[] cycles = _runs.Select(run => run.MinutesPerScan).Where(minutes => minutes > 0).ToArray();
        double minutesPerScan = cycles.Length > 0 ? cycles.Median() : 1; // no run has two scans of a window: nothing to move between
        const int signals = CrossRunSignals.FragmentCount;
        var file = _file.SafeFileHandle; // taking it writes out what is still in memory, so it is taken once, before several threads read
        double[] fragments = new double[apex.Length * signals], ms1 = new double[apex.Length];
        int[] ms1Follows = new int[apex.Length];
        Parallel.For(0, precursors.Length, new ParallelOptions { MaxDegreeOfParallelism = maxThreads }, p =>
        {
            var entry = _library.GetEntry(precursors[p])!;
            float[] intensities = DiaLibrarySearchEngine.QuantityIons(entry, _parameters).Select(i => entry.MatchedFragmentIons[i].Intensity).ToArray();
            var traces = Enumerable.Range(0, runs)
                .Select(r => double.IsNaN(apex[p * runs + r]) ? null : Traces(file, _runs[r].At[precursors[p]], intensities.Length)).ToArray();
            var read = CrossRunSignals.Read(traces, intensities, times.AsSpan(p * runs, runs), minutesPerScan);
            read.Fragments.CopyTo(fragments, p * runs * signals);
            read.Ms1.CopyTo(ms1, p * runs);
            for (int r = 0; r < runs; r++)
                ms1Follows[p * runs + r] = read.Ms1Follows[r] ? 1 : 0;
        });

        double[] amounts = CrossRunQuantity.Estimate(fragments, ms1, runs, signals, ms1Follows, maxThreads).Log2Amounts;
        // An amount compares one precursor's runs only. It is put on the scale of its fragments' summed areas, at the median run.
        // mzLib also gives an amount from MS1 alone. That is no quantity here: a run with no fragment has a sum of 0, and becomes NaN
        for (int p = 0; p < precursors.Length; p++)
        {
            double[] sums = fragments.AsSpan(p * runs * signals, runs * signals).ToArray().Chunk(signals).Select(run => run.Sum()).ToArray();
            var offsets = sums.Select((sum, r) => Math.Log2(sum) - amounts[p * runs + r]).Where(double.IsFinite).ToArray();
            double offset = offsets.Length > 0 ? offsets.Median() : double.NaN;
            for (int r = 0; r < runs; r++)
                amounts[p * runs + r] = sums[r] > 0 ? Math.Pow(2, amounts[p * runs + r] + offset) : double.NaN;
        }
        return reported.Select((run, r) => run.Select(match =>
        {
            int c = row[match.PrecursorIndex] * runs + r;
            var (value, kind) = double.IsNaN(apex[c]) ? (double.NaN, PrecursorQuantityKind.NotLooked)
                : double.IsFinite(amounts[c]) ? (amounts[c], PrecursorQuantityKind.Value) : (double.NaN, PrecursorQuantityKind.BelowFloor);
            return match with { Ms2Quantity = new PrecursorQuantity(value, kind, DiaLibrarySearchEngine.QuantityFloor) };
        }).ToList()).ToList();
    }

    /// <summary>One precursor's traces in one run, as <see cref="AddRun"/> wrote them. Several threads may read at once.</summary>
    private static PrecursorTraces Traces(SafeFileHandle file, long at, int ions)
    {
        const int scans = 2 * CrossRunSignals.ScansEachSide + 1;
        var values = new float[(ions + 1) * scans];
        var scored = new bool[ions];
        Fill(MemoryMarshal.AsBytes(values.AsSpan()), at);
        Fill(MemoryMarshal.AsBytes(scored.AsSpan()), at + sizeof(float) * (long)values.Length);
        var traces = values.Chunk(scans).ToArray();
        return new PrecursorTraces(traces[..ions], traces[ions], CrossRunSignals.ScansEachSide, scored);

        void Fill(Span<byte> into, long from)
        {
            while (into.Length > 0)
            {
                int n = RandomAccess.Read(file, into, from);
                if (n == 0)
                    throw new EndOfStreamException("The DIA search's temporary traces file ends early.");
                into = into[n..];
                from += n;
            }
        }
    }

    public void Dispose() => _file.Dispose();
}
