from core.ml_classifier import train_model


def main():
    train_model()
    import pandas as pd

    df = pd.read_csv("data/jee_reactions.csv")
    print(df.head(10))
    print("Unique labels:", df["label"].nunique())
    print("Total samples:", len(df))


if __name__ == "__main__":
    main()
