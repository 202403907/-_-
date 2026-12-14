from Bio.Seq import Seq
import csv
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def validate_dna(dna):
    dna = dna.upper().replace(" ", "").replace("\n", "")

    if not dna:
        raise ValueError("DNA 서열이 비어 있습니다.")

    invalid = set(dna) - set("ATGC")
    if invalid:
        raise ValueError(f"잘못된 염기가 있습니다: {invalid}")

    if len(dna) % 3 != 0:
        raise ValueError("DNA 서열 길이는 3의 배수여야 합니다.")

    return dna


def translate_dna(dna):
    codons = [dna[i:i+3] for i in range(0, len(dna), 3)]
    amino_acids = str(Seq(dna).translate())

    # 첫 번째 종결 코돈까지만 번역
    stop_index = amino_acids.find("*")
    if stop_index != -1:
        amino_acids = amino_acids[:stop_index + 1]

    return codons, amino_acids


def calculate_difference(original_aa, mutated_aa):
    position_differences = sum(
        a != b for a, b in zip(original_aa, mutated_aa)
    )
    length_difference = abs(len(original_aa) - len(mutated_aa))

    return position_differences + length_difference


def classify_mutation(original_codon, mutated_codon):
    original_aa = str(Seq(original_codon).translate())
    mutated_aa = str(Seq(mutated_codon).translate())

    if original_codon == mutated_codon:
        return "변화 없음"
    elif original_aa == mutated_aa:
        return "사일런트"
    elif mutated_aa == "*" and original_aa != "*":
        return "넌센스"
    else:
        return "미스센스"


def apply_mutation(dna, position, new_base):
    if position < 1 or position > len(dna):
        raise ValueError("변이 위치가 DNA 범위를 벗어났습니다.")

    new_base = new_base.upper()

    if new_base not in "ATGC":
        raise ValueError("염기는 A, T, G, C 중 하나여야 합니다.")

    changed = list(dna)
    changed[position - 1] = new_base

    return "".join(changed)


def analyze_mutations():
    print("=" * 50)
    print("DNA 염기 변이에 따른 아미노산 변화 예측 프로그램")
    print("=" * 50)

    original_dna = validate_dna(
        input("\n기준 DNA 서열을 입력하세요: ")
    )

    original_codons, original_aa = translate_dna(original_dna)

    print("\n[기준 서열 분석]")
    print("DNA:", original_dna)
    print("코돈:", " ".join(original_codons))
    print("아미노산:", original_aa)

    count = int(input("\n분석할 변이 개수를 입력하세요: "))

    if count < 1 or count > 20:
        raise ValueError("변이 개수는 1~20개로 입력하세요.")

    fields = [
        "이름", "변이 유형", "DNA 서열", "코돈",
        "아미노산 서열", "아미노산 차이 수"
    ]

    results = [{
        "이름": "기준 서열",
        "변이 유형": "기준",
        "DNA 서열": original_dna,
        "코돈": " ".join(original_codons),
        "아미노산 서열": original_aa,
        "아미노산 차이 수": 0
    }]

    names = []
    differences = []

    for i in range(count):
        print(f"\n[변이 {i+1} 입력]")

        position = int(input("변이 위치(1부터 시작): "))
        new_base = input("치환할 염기(A/T/G/C): ").upper()

        mutated_dna = apply_mutation(
            original_dna, position, new_base
        )

        mutated_codons, mutated_aa = translate_dna(mutated_dna)

        codon_index = (position - 1) // 3

        original_codon = original_codons[codon_index]
        mutated_codon = mutated_codons[codon_index]

        mutation_type = classify_mutation(
            original_codon, mutated_codon
        )

        difference_count = calculate_difference(
            original_aa, mutated_aa
        )

        print("\n변이 유형:", mutation_type)
        print("변이 전 코돈:", original_codon)
        print("변이 후 코돈:", mutated_codon)
        print("변이 전 아미노산:", original_aa)
        print("변이 후 아미노산:", mutated_aa)
        print("아미노산 차이 수:", difference_count)

        results.append({
            "이름": f"변이 {i+1}",
            "변이 유형": mutation_type,
            "DNA 서열": mutated_dna,
            "코돈": " ".join(mutated_codons),
            "아미노산 서열": mutated_aa,
            "아미노산 차이 수": difference_count
        })

        names.append(f"{mutation_type} {i+1}")
        differences.append(difference_count)

    with open(
        "dna_mutation_results.csv",
        "a",
        newline="",
        encoding="utf-8-sig"
    ) as file:
        writer = csv.DictWriter(file, fieldnames=fields)

        if file.tell() == 0:
            writer.writeheader()

        writer.writerows(results)

    print("\nCSV 파일 저장 완료")

    plt.figure(figsize=(9, 5))
    plt.bar(names, differences)
    plt.title("Amino Acid Differences After Mutation")
    plt.xlabel("Mutation Type")
    plt.ylabel("Number of Different Amino Acids")
    plt.grid(axis="y", linestyle="--", alpha=0.4)
    plt.tight_layout()

    plt.savefig(
        "dna_mutation_graph.png",
        dpi=300,
        bbox_inches="tight"
    )
    plt.close()

    print("그래프 저장 완료")
    print("\n모든 분석이 완료되었습니다.")


if __name__ == "__main__":
    try:
        analyze_mutations()
    except ValueError as error:
        print("\n입력 오류:", error)
    except Exception as error:
        print("\n예상하지 못한 오류:", error)
