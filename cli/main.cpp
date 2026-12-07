// cabgen — command line front end of the physics core (ARCHITECTURE.md §3). Implemented in phase 1.
#include <CLI/CLI.hpp>
int main(int argc, char** argv) {
    CLI::App app{"cabgen — physics-based guitar cabinet IR generator"};
    app.require_subcommand(0, 1);
    CLI11_PARSE(app, argc, argv);
    return 0;
}
