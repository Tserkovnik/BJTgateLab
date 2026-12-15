using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;

namespace BJTgateLab
{
    enum Kind { V, R, Q, P, D }        // P = PNP                 // тип элемента

    class Device                          // один элемент схемы
    {
        public string Name = "";
        public Kind Kind;
        public int A, B, C;               // узлы: R/V -> A,B; Q -> A=C(колл), B=база, C=эмит
        public double Value;              // R: ом, V: вольт, Q: beta
        public bool IsInput; 
        public double High, Low;
    }

    class Netlist                         // вся схема
    {
        public List<Device> Devices = new List<Device>();
        public List<string> NodeNames = new List<string>();
        public Dictionary<string, int> NodeIndex = new Dictionary<string, int>();

        public List<int> Inputs = new List<int>();
        public int OutNode = -1;

        public Netlist() { NodeNames.Add("0"); NodeIndex["0"] = 0; }  // земля = узел 0

        public int Node(string name)      // имя узла -> номер (новые добавляются)
        {
            if (!NodeIndex.ContainsKey(name))
            {
                NodeIndex[name] = NodeNames.Count;
                NodeNames.Add(name);
            }
            return NodeIndex[name];
        }
    }

    class Program
    {
        static Netlist Parse(string[] lines)
        {
            var nl = new Netlist();
            var ins = new List<string[]>(); string outName = null;
            foreach (var raw in lines)
            {
                string line = raw.Trim();
                if (line.Length == 0 || line[0] == '#' || line[0] == '*') continue;
                // твой же приём из Timus:
                string[] t = line.Split((char[])null, StringSplitOptions.RemoveEmptyEntries);
                var d = new Device { Name = t[1] };
                if (t[0].ToUpper() == "IN")  { ins.Add(t); continue; }
                if (t[0].ToUpper() == "OUT") { outName = t[1]; continue; }
                switch (t[0].ToUpper())
                {
                    case "V":
                        d.Kind = Kind.V;
                        d.A = nl.Node(t[2]); d.B = nl.Node(t[3]);
                        d.Value = double.Parse(t[4], CultureInfo.InvariantCulture);
                        break;
                    case "R":
                        d.Kind = Kind.R;
                        d.A = nl.Node(t[2]); d.B = nl.Node(t[3]);
                        d.Value = double.Parse(t[4], CultureInfo.InvariantCulture);
                        break;
                    case "Q":
                    case "P":
                        d.Kind = t[0].ToUpper() == "P" ? Kind.P : Kind.Q;
                        d.A = nl.Node(t[2]); d.B = nl.Node(t[3]); d.C = nl.Node(t[4]);
                        d.Value = double.Parse(t[5], CultureInfo.InvariantCulture);
                        break;
                    case "D":
                        d.Kind = Kind.D;
                        d.A = nl.Node(t[2]);           // анод
                        d.B = nl.Node(t[3]);           // катод
                        d.Value = t.Length > 4 ? double.Parse(t[4], CultureInfo.InvariantCulture) : 0;
                        break;
                    default:
                        throw new Exception("Неизвестный элемент: " + t[0]);
                }
                nl.Devices.Add(d);
            }
            foreach (var q in ins)
                for (int i = 0; i < nl.Devices.Count; i++)
                    if (nl.Devices[i].Kind == Kind.V && nl.Devices[i].Name == q[1])
                    {
                        nl.Devices[i].IsInput = true;
                        nl.Devices[i].High = double.Parse(q[2], CultureInfo.InvariantCulture);
                        nl.Devices[i].Low  = double.Parse(q[3], CultureInfo.InvariantCulture);
                        nl.Inputs.Add(i);
                    }
            if (outName != null)
            {
                if (!nl.NodeIndex.ContainsKey(outName)) throw new Exception("OUT: нет узла " + outName);
                nl.OutNode = nl.NodeIndex[outName];
            }
            return nl;
        }

        static void Main(string[] args)
        {
            string path = args.Length > 0 ? args[0] : "nand.txt";
            Netlist nl = Parse(File.ReadAllLines(path));

            Console.WriteLine("Узлы:");
            for (int i = 0; i < nl.NodeNames.Count; i++)
                Console.WriteLine($"  {i} = {nl.NodeNames[i]}");

            Console.WriteLine("Элементы:");
            foreach (var d in nl.Devices)
            {
                string nodes = (d.Kind == Kind.Q || d.Kind == Kind.P) ? $"{d.A},{d.B},{d.C}" : $"{d.A},{d.B}";
                Console.WriteLine($"  {d.Name} [{d.Kind}] узлы=({nodes}) значение={d.Value}");
            }

            var sv = new Solver(nl);
            double[] x = sv.Solve();
            Console.WriteLine($"Итераций: {sv.Iters}, невязка: {sv.FinalNorm:e2}");
            Console.WriteLine("Напряжения:");
            for (int i = 0; i < nl.NodeNames.Count; i++)
                Console.WriteLine($"  {nl.NodeNames[i]} = {(i == 0 ? 0 : x[i - 1]):F4} В");
            
            Analyze(nl);
        }

        static double VoltOf(double[] x, int node) => node == 0 ? 0 : x[node - 1];
        static double MaxDiff(double[] a, double[] b)
        { double m = 0; for (int i = 0; i < a.Length; i++) m = Math.Max(m, Math.Abs(a[i] - b[i])); return m; }

        static void Analyze(Netlist nl)
        {
            if (nl.OutNode < 0 || nl.Inputs.Count == 0) { Console.WriteLine("нет разметки IN/OUT"); return; }

            var probe = new Solver(nl);
            double[] s0 = probe.Solve();
            double[] s1 = new Solver(nl).Solve(probe.StartAllAt(5));
            if (MaxDiff(s0, s1) > 1e-4)
            { Console.WriteLine("!!! равновесий несколько: схема последовательностная, таблицу не строю"); return; }

            int k = nl.Inputs.Count;
            double vMin = double.MaxValue, vMax = double.MinValue, kMin = double.MaxValue, pMax = 0;
            string hdr = "";
            foreach (int i in nl.Inputs) hdr += nl.Devices[i].Name + " ";
            Console.WriteLine($"Комбинации ({hdr.Trim()}):");
            for (int mask = 0; mask < (1 << k); mask++)
            {
                for (int i = 0; i < k; i++)
                {
                    var d = nl.Devices[nl.Inputs[i]];
                    // выставление входов:
                    d.Value = ((mask >> (k - 1 - i)) & 1) == 1 ? d.High : d.Low;
                }
                var sv = new Solver(nl);
                var x = sv.Solve();
                double vout = VoltOf(x, nl.OutNode);
                vMin = Math.Min(vMin, vout); vMax = Math.Max(vMax, vout);

                // печать битов:
                string bits = "";
                for (int i = 0; i < k; i++) bits += ((mask >> (k - 1 - i)) & 1).ToString();

                string trans = ""; double pTot = 0;
                for (int i = 0; i < nl.Devices.Count; i++)
                {
                    var d = nl.Devices[i];
                    if (d.Kind != Kind.Q && d.Kind != Kind.P) continue;
                    sv.Currents(i, x, Solver.Gadd, out double Ic, out double Ib, out double Ie);
                    pTot += Math.Abs(VoltOf(x, d.A) - VoltOf(x, d.C)) * Math.Abs(Ic)
                        + Math.Abs(VoltOf(x, d.B) - VoltOf(x, d.C)) * Math.Abs(Ib);
                    if (Ib > 1e-6) { double kk = d.Value * Ib / Ic; kMin = Math.Min(kMin, kk); trans += $" {d.Name}:k={kk:F1}"; }
                    else trans += $" {d.Name}:off";
                }
                pMax = Math.Max(pMax, pTot);

                double isup = 0;
                for (int i = 0; i < nl.Devices.Count; i++)
                    if (nl.Devices[i].Kind == Kind.V && !nl.Devices[i].IsInput) isup += Math.Abs(x[sv.BranchOf(i)]);

                double iin = 0;
                for (int i = 0; i < nl.Devices.Count; i++)
                    if (nl.Devices[i].Kind == Kind.V && nl.Devices[i].IsInput) iin += Math.Abs(x[sv.BranchOf(i)]);

                Console.WriteLine($"  {bits} | OUT={vout:F4} В |{trans} | P_тр≈{pTot * 1000:F1} мВт | I_шин≈{isup * 1000:F2} мА | I_вх≈{iin * 1000:F2} мА");
            }
            Console.WriteLine($"сводка: OUT {vMin:F4}..{vMax:F4} В, k_min={(kMin == double.MaxValue ? 0 : kMin):F1}, P_тр_max≈{pMax * 1000:F1} мВт");
        }
    }
}