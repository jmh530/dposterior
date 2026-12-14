import posterior;
import posterior.mir;
import mir.ndslice : sliced;
import std.stdio : writeln;

void main()
{
    auto saved = [99., 1, 3, 2, 6, 4, 5, 99, 2, 4, 1, 5, 3, 7];
    auto draws = asDraws(saved.sliced(2, 7, 1), ["theta"], 1);
    auto theta = draws["theta"];
    writeln(draws.warmup["theta"][0, 0]);
    writeln(summarizeDraws(theta));
}
