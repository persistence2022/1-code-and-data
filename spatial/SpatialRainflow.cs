using System;
using System.IO;
using System.Threading.Tasks;

internal static class SpatialRainflow
{
    private static double Contribution(double range)
    {
        return range * range * range * Math.Min(1.0, range * range);
    }

    private static double Damage(double[] h, int j, double[] loads, double[] stack)
    {
        double fx = h[j], fy = h[j + 1], fz = h[j + 2];
        double mx = h[j + 3], my = h[j + 4], mz = h[j + 5];
        double last = 0, damage = 0;
        int count = 0, direction = 0;
        for (int i = 0; i <= loads.Length; i += 6)
        {
            if (i < loads.Length)
            {
                double stress = fx * loads[i] + fy * loads[i + 1] + fz * loads[i + 2]
                              + mx * loads[i + 3] + my * loads[i + 4] + mz * loads[i + 5];
                if (i == 0)
                {
                    stack[count++] = stress;
                    last = stress;
                    continue;
                }
                if (stress == last) continue;
                int step = stress > last ? 1 : -1;
                bool reversal = direction != 0 && direction != step;
                if (reversal) stack[count++] = last;
                last = stress;
                direction = step;
                if (!reversal) continue;
            }
            else
            {
                if (direction == 0) return 0;
                stack[count++] = last;
            }

            while (count >= 4)
            {
                double range = Math.Abs(stack[count - 2] - stack[count - 3]);
                if (range > Math.Abs(stack[count - 4] - stack[count - 3]) ||
                    range > Math.Abs(stack[count - 1] - stack[count - 2])) break;
                damage += Contribution(range);
                stack[count - 3] = stack[count - 1];
                count -= 2;
            }
        }
        for (int k = 1; k < count; k++)
            damage += 0.5 * Contribution(Math.Abs(stack[k] - stack[k - 1]));
        return damage / 1.0e7;
    }

    private static double[] ReadBlock(BinaryReader reader, int rows)
    {
        int bytes = checked(6 * rows * sizeof(double));
        byte[] input = reader.ReadBytes(bytes);
        if (input.Length != bytes) throw new EndOfStreamException();
        double[] values = new double[6 * rows];
        Buffer.BlockCopy(input, 0, values, 0, bytes);
        return values;
    }

    public static void Main(string[] args)
    {
        if (!BitConverter.IsLittleEndian) throw new PlatformNotSupportedException();
        var input = new BinaryReader(Console.OpenStandardInput());
        int sites = input.ReadInt32(), records = input.ReadInt32();
        double[] h = ReadBlock(input, sites);
        var loads = new double[records][];
        var result = new double[records][];
        for (int i = 0; i < records; i++)
        {
            loads[i] = ReadBlock(input, input.ReadInt32());
            result[i] = new double[sites];
        }
        var options = new ParallelOptions { MaxDegreeOfParallelism = int.Parse(args[1]) };
        Parallel.For(0, records, options, i =>
        {
            var stack = new double[loads[i].Length / 6 + 1];
            for (int j = 0; j < sites; j++)
                result[i][j] = Damage(h, 6 * j, loads[i], stack);
        });
        using (var output = new BinaryWriter(File.Open(args[0], FileMode.CreateNew)))
            foreach (double[] row in result)
                foreach (double d in row) output.Write(d);
    }
}
