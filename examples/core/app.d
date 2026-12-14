import posterior;
import std.stdio : writeln;

void main()
{
    auto x = [[1., 3, 2, 6, 4, 5], [2., 4, 1, 5, 3, 7]];
    auto work = McmcWorkspace(12);
    writeln(summarizeDraws(x, work));
    writeln(equalTailed(x, .90));
    writeln(probability!(v => v > 3)(x));
}
