# User profiles

Created by: Claude (AI assistant) | Validated by user: no (marked 2026-12-29; code-only md5 in claude_work/MARKERS_README.md)

Each member of the group keeps their simulation profiles in one file in this
folder, `profiles_<user>.m`. The folder is synced to every lab computer, so
everyone can see, collect and render everyone's profiles. `saved_profiles.m`
lists them after its own profiles, file by file in alphabetical order.

## Getting started

1. Copy `template_profiles.m` to `profiles_<user>.m`. `<user>` must be a valid
   MATLAB name: letters, digits and underscores, starting with a letter (for
   example `profiles_jsmith.m`).
2. Rename the function on its first line to `profiles_<user>`.
3. Edit the example profile, or add more in the same way. The profile fields
   are documented at the top of `saved_profiles.m`.
4. Open the GUI (`launch_gui`). Your profiles are at the end of the list.

## Rules

- **Edit only your own file.** Two people editing one file on different
  computers produce a Syncthing conflict copy (`*.sync-conflict-*`).
- **Profile names must be unique across all files**, including
  `saved_profiles.m`. A name that is already used is skipped with a warning,
  because collectors find profiles by name. Start your names with your
  initials.
- **Do not rename a profile you have collected data for** if a collector uses
  that name. Results themselves are matched by the simulation parameters, not
  by the name, so renaming never loses data.
- **Identical configurations share data.** Two users who define the same
  configuration (same parameters) read and add to the same results.
- **A file with an error is skipped with a warning** and does not affect
  anyone else. Check the MATLAB command window after editing.

## What is synced and what is not

These files are synced between lab computers but are not in the GitHub
repository (`.gitignore`). Only this README and `template_profiles.m` are
published.
