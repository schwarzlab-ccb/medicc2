#include <cassert>
#include "medicc/fstengine/src/fstengine.cpp"

int main() {
    assert((chromosome_words("1XX2X") == std::vector<std::string>{"1", "", "2", ""}));
    void *handle = fstengine_load("medicc/objects/ancestral_parts.txt", 0);
    assert(handle != nullptr);
    const char *text = fstengine_history(handle, "1XX1X", "2XX2X");
    assert(text != nullptr);
    assert(std::string(text) ==
           "1\nloss\t1XX1X\t1XX1X\ngain\t1XX1X\t1XX1X\nwgd\t1XX1X\t2XX2X\n"
           "loss\t2XX2X\t2XX2X\ngain\t2XX2X\t2XX2X\n");
    std::string expected(text);  // Both entry points share an output buffer.
    int wgds = -1;
    double cost = fstengine_branch_score(handle, "1XX1X", "2XX2X", &wgds);
    assert(cost == 1 && wgds == 1);
    const char *saved = fstengine_history_from_score(handle, "1XX1X", "2XX2X", cost, wgds);
    assert(saved && std::string(saved) == expected);
    assert(!fstengine_history_from_score(handle, "1XX1X", "2XX2X", 0, wgds));
    // A real doubling followed by A maps 1 -> 2 -> 3; the child acceptor repeats 3.
    auto &m = *static_cast<Model *>(handle);
    auto path = chromosome_history_path("1", "3", {&m.doubling, &m.a}, 1);
    assert(path.cost == 1);
    fst::ArcIterator<Vec> arcs(path.fst, path.fst.Start());
    assert(!arcs.Done());
    const auto arc = arcs.Value();
    assert(path.fst.InputSymbols()->Find(arc.ilabel) == "1");
    assert(path.fst.OutputSymbols()->Find(arc.olabel) == "233");
    assert(path.fst.Final(arc.nextstate) != W::Zero());
    am_free(handle);
}
