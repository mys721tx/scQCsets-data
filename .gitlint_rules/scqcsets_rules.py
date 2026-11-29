# SPDX-License-Identifier: GPL-3.0-or-later
"""gitlint rules for the commit messages of scQCsets."""

import re

from gitlint.rules import CommitRule, RuleViolation

TITLE = re.compile(r"^[a-z]+(?:\([a-z0-9-]+\))?: (\w+)(.*)$")
TRAILER = re.compile(r"^[A-Za-z]+(?:-[A-Za-z]+)+: ")


def third_person(verb: str) -> str:
    """Return a verb in the third person singular, such as Adds for add."""
    if re.search(r"(s|sh|ch|x|z|o)$", verb):
        verb += "es"
    elif re.search(r"[^aeiou]y$", verb):
        verb = verb[:-1] + "ies"
    else:
        verb += "s"
    return verb[0].upper() + verb[1:]


class BodyRestatesTitle(CommitRule):
    """The body starts by restating the title in the third person.

    The title fix: decode GFF3 escapes in build.py wants a body that starts
    with Decodes GFF3 escapes in build.py.
    """

    name = "body-restates-title"
    id = "UC1"

    def validate(self, commit):
        match = TITLE.match(commit.message.title)
        body = " ".join(line.strip() for line in commit.message.body if line.strip())
        if not match or not body:
            return []
        words = [match.group(1)] + match.group(2).rstrip(".!?").split()
        expected = " ".join([third_person(words[0])] + words[1:]) + "."
        found = body.split()[: len(words)]
        # A later verb joined by "and" may take the third person too.
        same = len(found) == len(words) and found[-1].endswith(".")
        if same:
            found[-1] = found[-1][:-1]
            same = found[0] == third_person(words[0]) and all(
                got in (want, third_person(want).lower())
                for got, want in zip(found[1:], words[1:], strict=True)
            )
        if same:
            return []
        return [RuleViolation(self.id, f'Body does not start with "{expected}"', body)]


class NoTrailers(CommitRule):
    """The message has no trailers such as Co-Authored-By."""

    name = "no-trailers"
    id = "UC2"

    def validate(self, commit):
        return [
            RuleViolation(self.id, "Message has a trailer", line, number + 2)
            for number, line in enumerate(commit.message.body)
            if TRAILER.match(line)
        ]
