"""Practice the reaction labels stored in data/jee_reactions.csv.

This does not call RDKit or a GPU. It quizzes the labels already in the file.
"""

import argparse
import csv
from pathlib import Path


def load_questions(path="data/jee_reactions.csv"):
    questions = []
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            questions.append(
                {
                    "prompt": f"{row['reactants']} -> {row['products']}",
                    "label": row["label"].strip(),
                }
            )
    return questions


def score_answer(given, label):
    return given.strip().lower() == label.strip().lower()


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Print practice reactions from the JEE dataset.")
    parser.add_argument("--csv", default="data/jee_reactions.csv")
    parser.add_argument("--limit", type=int, default=4)
    args = parser.parse_args(argv)
    questions = load_questions(args.csv)[: args.limit]
    for index, question in enumerate(questions, start=1):
        print(f"{index}. {question['prompt']}")
        print(f"   label: {question['label']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
